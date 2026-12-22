// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/curves3d.hpp"

#include <cmath>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <string>

#include "planex/brep/freecurves.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    namespace {

        std::string Index(size_t i) { return std::to_string(i); }

        // a polyline's corners: the unit directions into and out of each point and the cut of each rounded one
        struct Corners {
            std::vector<Vector3> in, out;
            std::vector<double> cut;

            Corners(const std::vector<Vector3> &points, bool closed, const std::map<size_t, double> &radii) {
                const size_t n = points.size();
                cut.assign(n, 0.0);
                in.resize(n);
                out.resize(n);
                for (size_t i = 0; i < n; ++i) {
                    in[i] = Normalized(points[i] - points[(i + n - 1) % n]);
                    out[i] = Normalized(points[(i + 1) % n] - points[i]);
                }
                for (const auto &[i, r] : radii) {
                    if (i >= n)
                        throw std::invalid_argument("Polyline: a radius at point " + Index(i) + ", which it does not have");
                    if (!closed && (i == 0 || i == n - 1))
                        throw std::invalid_argument("Polyline: point " + Index(i) + " is an end, which has no corner to round");
                    if (!(r > 0.0))
                        throw std::invalid_argument("Polyline: the radius at point " + Index(i) + " is not above 0");
                    const double turn = AngleBetween(in[i], out[i]);
                    if (turn <= curveAngular || turn >= std::numbers::pi - curveAngular)
                        throw std::invalid_argument("Polyline: point " + Index(i) + " is no corner to round: its lines run straight on or turn back");
                    cut[i] = r * std::tan(0.5 * turn);
                }
            }
        };

    }

    Shape3d PointShape(const Vector3 &p) {
        Shape3d shape;
        shape.AddVertex(p);
        return shape;
    }

    Shape3d ChainShape(const std::vector<Curve3d> &edges, const std::vector<Vector3> &points) {
        Shape3d shape;
        for (const Vector3 &p : points)
            shape.AddVertex(p);
        const uint32_t n = (uint32_t)points.size();
        for (uint32_t k = 0; k < (uint32_t)edges.size(); ++k)
            shape.Add(Edge3d{edges[k], k, (k + 1) % n});
        return shape;
    }

    Shape3d PolylineShape(const std::vector<Vector3> &points, bool closed, const std::map<size_t, double> &radii) {
        const size_t n = points.size();
        if (n < (closed ? 3u : 2u))
            throw std::invalid_argument(closed ? "Polyline: a closed polyline needs three points" : "Polyline: two points at least");
        const size_t segments = closed ? n : n - 1;
        for (size_t i = 0; i < segments; ++i)
            if (Norm(points[i] - points[(i + 1) % n]) <= curveConfusion)
                throw std::invalid_argument("Polyline: points " + Index(i) + " and " + Index((i + 1) % n) + " are one point");
        const Corners corners(points, closed, radii);
        for (size_t i = 0; i < segments; ++i) {
            const size_t j = (i + 1) % n;
            const double length = Norm(points[i] - points[j]);
            if (corners.cut[i] + corners.cut[j] > length + curveConfusion)
                throw std::invalid_argument("Polyline: the radii at points " + Index(i) + " and " + Index(j) + " do not fit: their arcs take " +
                                            NumberText(corners.cut[i] + corners.cut[j]) + " of the line between them, which is " + NumberText(length) +
                                            " long");
        }
        std::vector<Curve3d> edges;
        std::vector<Vector3> starts;
        for (size_t i = 0; i < segments; ++i) {
            const size_t j = (i + 1) % n;
            const Vector3 from = points[i] + corners.out[i] * corners.cut[i], to = points[j] - corners.in[j] * corners.cut[j];
            if (Norm(to - from) > curveConfusion) {
                edges.push_back(FreeLine(from, to));
                starts.push_back(from);
            }
            if (corners.cut[j] > 0.0) {
                edges.push_back(FreeArcLeaving(to, corners.in[j], points[j] + corners.out[j] * corners.cut[j]));
                starts.push_back(to);
            }
        }
        if (!closed) {
            const size_t last = n - 1;
            starts.push_back(points[last]);
        }
        return ChainShape(edges, starts);
    }

    std::optional<double> HitOnPlane(const Vector3 &origin, const Vector3 &direction, const AxisSystem &plane) {
        const double along = Dot(direction, plane.Normal());
        if (std::abs(along) <= curveAngular)
            return std::nullopt;
        const double t = Dot(plane.Origin() - origin, plane.Normal()) / along;
        return t > curveConfusion ? std::optional<double>(t) : std::nullopt;
    }

}
