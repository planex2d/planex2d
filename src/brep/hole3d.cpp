// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/hole3d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/face3d.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/curves/edge.hpp"
#include "planex/shape/face.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        // px3's bound on OCC (hole.cpp): OCC's Precision::Confusion
        constexpr double confusion = 1e-7;

        std::string Which(size_t k) { return "hole " + std::to_string(k + 1); }

        // px3's seam on OCC: the x OCC's frame about d takes (gp_Ax2), the coordinate least along d set to 0
        Vector3 SeamDirection(const Vector3 &d) {
            const double a = std::abs(d.x), b = std::abs(d.y), c = std::abs(d.z);
            if (b <= a && b <= c)
                return a > c ? Vector3{-d.z, 0.0, d.x} : Vector3{d.z, 0.0, -d.x};
            if (a <= b && a <= c)
                return b > c ? Vector3{0.0, -d.z, d.y} : Vector3{0.0, d.z, -d.y};
            return a > b ? Vector3{-d.y, d.x, 0.0} : Vector3{d.y, -d.x, 0.0};
        }

        // past the shape's box along the axis by a thousandth of its size
        double Beyond(const Shape3d &s, const Vector3 &center, const Vector3 &dir) {
            BBox3 box;
            for (const Face3d &f : s.Faces())
                box.Grow(f.Box());
            double far = 0.0;
            for (int corner = 0; corner < 8; ++corner) {
                const Vector3 p{(corner & 1) ? box.hi.x : box.lo.x, (corner & 2) ? box.hi.y : box.lo.y, (corner & 4) ? box.hi.z : box.lo.z};
                far = std::max(far, Dot(p - center, dir));
            }
            return far + 1e-3 * Norm(box.hi - box.lo);
        }

        // the axis's hits on the shape's faces ahead of the centre, up to past its box
        std::vector<double> HitsAhead(const Shape3d &s, const Vector3 &center, const Vector3 &dir) {
            std::vector<double> ahead;
            const double far = Beyond(s, center, dir);
            for (const Face3d &f : s.Faces())
                for (const RayHit &h : f.Hits(center, dir, far))
                    if (h.t > confusion)
                        ahead.push_back(h.t);
            return ahead;
        }

    }

    // px3's on OCC (hole.cpp Depth): through reaches past the target's box along the axis by a thousandth of its size
    double Hole3d::Depth(const Shape3d &target, const Vector3 &center, size_t k) const {
        if (length)
            return *length;
        if (plane) {
            const Vector3 n = Dot(plane->Normal(), dir) < 0.0 ? plane->Normal() * -1.0 : plane->Normal();
            const double slope = Dot(n, dir);
            if (slope <= 1e-9)
                throw std::invalid_argument("Hole(until=): the axis of " + Which(k) + " runs along the plane, which it never reaches");
            const double t = (Dot(plane->Origin() - center, n) + offset) / slope;
            if (t <= confusion)
                throw std::invalid_argument("Hole(until=): the end does not lie ahead of " + Which(k) + " along dir; move it or turn dir around with "
                                            "reverse=True");
            return t;
        }
        if (surface) {
            const std::vector<double> ahead = HitsAhead(*surface, center, dir);
            if (ahead.empty())
                throw std::invalid_argument("Hole(until=): the axis of " + Which(k) + " misses the face ahead");
            return *std::min_element(ahead.begin(), ahead.end());
        }
        if (reach == Until::No)
            return Beyond(target, center, dir);
        const std::vector<double> ahead = HitsAhead(target, center, dir);
        if (ahead.empty())
            throw std::invalid_argument(std::string("Hole(until=px.") + (reach == Until::First ? "first" : "last") + "): the axis of " + Which(k) +
                                        " meets no face of the target ahead");
        const double t = (reach == Until::First ? *std::min_element(ahead.begin(), ahead.end()) : *std::max_element(ahead.begin(), ahead.end())) + offset;
        if (t <= confusion)
            throw std::invalid_argument("Hole(until=, offset=): the offset puts the end of " + Which(k) + " behind its start");
        return t;
    }

    // in the plane of the axis: h the depth along it, v the radius, counterclockwise from the start on the axis
    std::vector<Vertex> Hole3d::Outline(double r, double depth, bool isThrough, size_t k) const {
        std::vector<Vertex> out{{0.0, 0.0}};
        out.push_back({pointAngle && !isThrough ? depth + r / std::tan(*pointAngle / 2.0) : depth, 0.0});
        out.push_back({depth, r});
        if (counterbore) {
            const auto [d, deep] = *counterbore;
            if (!(d / 2.0 > r) || !(deep < depth))
                throw std::invalid_argument("Hole(counterbore=): the counterbore of " + Which(k) + " (d = " + NumberText(d) + ", depth = " +
                                            NumberText(deep) + ") is not wider than the hole or not shallower");
            out.insert(out.end(), {{deep, r}, {deep, d / 2.0}, {0.0, d / 2.0}});
        } else if (countersink) {
            const auto [d, angle] = *countersink;
            const double sink = (d / 2.0 - r) / std::tan(angle / 2.0);
            if (!(d / 2.0 > r) || !(sink < depth))
                throw std::invalid_argument("Hole(countersink=): the countersink of " + Which(k) + " (d = " + NumberText(d) +
                                            ") is not wider than the hole or reaches past its end");
            out.insert(out.end(), {{sink, r}, {0.0, d / 2.0}});
        } else {
            out.push_back({0.0, r});
        }
        return out;
    }

    Shape3d Hole3d::Tool(const Shape3d &target, const Vector3 &center, double d, size_t k) const {
        const double depth = Depth(target, center, k);
        const std::vector<Vertex> outline = Outline(d / 2.0, depth, !length && !plane && !surface && reach == Until::No, k);
        Wire w;
        for (size_t i = 0; i < outline.size(); ++i)
            w.Add(Line(outline[i], outline[(i + 1) % outline.size()]));
        const AxisSystem frame(center, Cross(dir, SeamDirection(dir)), dir);
        return RevolvedSolid(Face(std::move(w)), frame, {0.0, 0.0}, {1.0, 0.0}, 360.0);
    }

}
