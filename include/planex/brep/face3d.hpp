// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <mutex>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/faceintegral.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"
#include "planex/shape/face.hpp"
#include "planex/shape/measure.hpp"

namespace planex2d {

    // t along the ray; isGrazing: the ray meets the surface at a glancing angle there, or runs in it
    struct RayHit {
        double t = 0.0;
        Where where = Where::Outside;
        bool isGrazing = false;
    };

    double OffCourse(const SurfaceMap &map, const Edge &picture, const Vector3 &p);
    // the fraction along the picture where its course comes nearest p (OffCourse's foot)
    double CourseFoot(const SurfaceMap &map, const Edge &picture, const Vector3 &p);

    struct FreeSpline3d;
    BBox3 CourseBox(const SurfaceMap &map, const Edge &picture);
    BBox3 CourseBox(const FreeSpline3d &curve);

    // the domain's edges are the face's pictures of its 3D edges, linked by their props' edge3d. Beside the domain (a
    // Glue's contacts): inner edges, each a picture run along its edge and used by the face on both sides,
    // and inner vertices, the shape's vertex indices
    class Face3d {
        private:
            SurfaceMap map;
            Face domain;
            BBox3 box;
            std::vector<Edge> inner;
            std::vector<uint32_t> innerVertices;
            double tolerance = 0.0;
            // the domain's edges in the 2D edge grid (`PlanarIndex`) with their region's tolerance, made at a face's first
            // locate, owning the copy of the edges it indexes (shared by the face's copies); dropped where the domain changes.
            // A query marks the edges it has seen in the grid: one query at a time (locates on threads)
            struct Locator {
                Wire edges;
                double tol;
                PlanarIndex index;
                std::mutex querying;
                Locator(const Wire &w, double tol) : edges(w), tol(tol), index(edges, edges, tol) {}
            };
            mutable std::shared_ptr<Locator> locator;

            void UpdateBox();

        public:
            Face3d(SurfaceMap map, Face domain) : map(std::move(map)), domain(std::move(domain)) { UpdateBox(); }
            const SurfaceMap &Map() const { return map; }
            const Face &Domain() const { return domain; }
            const std::vector<Edge> &Inner() const { return inner; }
            const std::vector<uint32_t> &InnerVertices() const { return innerVertices; }
            void SetInner(std::vector<Edge> edges, std::vector<uint32_t> vertices) {
                inner = std::move(edges);
                innerVertices = std::move(vertices);
            }
            bool HasInner() const { return !inner.empty() || !innerVertices.empty(); }
            // the slab a file stored the surface with; 0 for what planex builds
            double Tolerance() const { return tolerance; }
            void SetTolerance(double t) { tolerance = t; }
            void SetProps(Properties p) { domain.SetProps(std::move(p)); }
            // a cut's number is one operation's own: none left from the one that made the face
            void ForgetCuts();
            Vector3 PointAt(const Vertex &uv) const { return ToXYZ(map, uv); }
            // the map's, not turned by a shell
            Vector3 NormalAt(const Vertex &uv) const { return Normal(map, uv); }
            Vertex UVOf(const Vector3 &p) const;
            // the copy the face holds of a point of its surface
            Vertex UVOf(const Vertex &uv) const;
            // p on the face's surface
            Where Locate(const Vector3 &p) const;
            // the point at uv, its (u, v) known
            Where LocateAt(const Vertex &uv) const;
            bool IsOnBorder(const Vector3 &p, double within) const;
            std::vector<RayHit> Hits(const Vector3 &origin, const Vector3 &direction, double far) const;
            double Distance(const Vector3 &p) const;
            Face3d &Translate(const Vector3 &v) {
                planex2d::Translate(map, v);
                box.lo = box.lo + v;
                box.hi = box.hi + v;
                return *this;
            }
            Face3d &Move(const RigidMotion &g) {
                planex2d::Move(map, g);
                UpdateBox();
                return *this;
            }
            // the domain and the inner pictures mirror in the map's line: the loops turn, and Outer reads them
            // counterclockwise again
            Face3d &Mirror(const AxisSystem &plane) {
                const std::array<Vertex, 2> line = planex2d::Mirror(map, plane);
                domain.Mirror(line[0], line[1]);
                locator.reset();
                for (Edge &e : inner)
                    std::visit([&](auto &x) { x.Mirror(line[0], line[1]); }, e);
                UpdateBox();
                return *this;
            }
            Face3d &Scale(const Vector3 &p, double s) {
                planex2d::Scale(map, p, s);
                domain.Scale(Vertex{0.0, 0.0}, s);
                locator.reset();
                for (Edge &e : inner)
                    std::visit([&](auto &x) { x.Scale(Vertex{0.0, 0.0}, s); }, e);
                UpdateBox();
                return *this;
            }
            std::vector<uint32_t> Edges3d() const {
                std::vector<uint32_t> out;
                for (const Edge &e : domain.Edges().Edges())
                    if (const Properties &p = PropsOf(e); p && p->edge3d && std::find(out.begin(), out.end(), *p->edge3d) == out.end())
                        out.push_back(*p->edge3d);
                return out;
            }
            std::vector<uint32_t> InnerEdges3d() const {
                std::vector<uint32_t> out;
                for (const Edge &e : inner)
                    out.push_back(*PropsOf(e)->edge3d);
                return out;
            }
            template <class G>
            double Largest(const G &g) const {
                const BBox box = domain.Box();
                double out = 0.0;
                for (int i = 0; i <= 4; ++i)
                    for (int j = 0; j <= 4; ++j) {
                        const Vertex uv{box.x0 + (box.x1 - box.x0) * i / 4.0, box.y0 + (box.y1 - box.y0) * j / 4.0};
                        out = std::max(out, std::abs(g(ToXYZ(map, uv), Normal(map, uv))));
                    }
                return out;
            }
            // the normal is the map's; size bounds |f| on the face and scales the error
            template <class F>
            double Integrate(const F &f, double size) const { return FaceIntegral<F>(map, domain, f, {size}).Value(); }
            // to a thousandth of size over the domain's box only, with how far off it may be
            template <class F>
            std::pair<double, double> IntegrateRoughly(const F &f, double size) const {
                const FaceIntegral<F> made(map, domain, f, {size}, KronrodRule::rough);
                return {made.Value(), made.Open()};
            }
            // N values in one pass: f gives an array, each value's size its own
            template <size_t N, class F>
            std::array<double, N> Integrate(const F &f, const std::array<double, N> &size) const { return FaceIntegral<F, N>(map, domain, f, size).Value(); }
            template <class F>
            double Integrate(const F &f) const { return Integrate(f, Largest(f)); }
            // holds the face, not the least box that does: the surface over the rectangle of its pictures. For telling
            // what cannot meet
            const BBox3 &Box() const { return box; }
            // the least box
            BBox3 TightBox() const;
            // the box a split face's pieces are ordered and picked by: an analytic face's least box, a B-spline, fillet or
            // offset face's the box of its edges (a bulge inside its outline not counted)
            BBox3 OrderBox() const;
            // planes, cylinders and cones: their (u, v) keeps lengths
            bool IsDeveloped() const {
                return !(std::holds_alternative<SphereMap>(map) || std::holds_alternative<TorusMap>(map) || std::holds_alternative<RollingBallMap>(map) ||
                         std::holds_alternative<BSplineMap>(map) || std::holds_alternative<OffsetMap>(map) || std::holds_alternative<NormalSweepMap>(map));
            }
            double Area() const {
                if (!IsDeveloped())
                    return Integrate([](const Vector3 &, const Vector3 &) { return 1.0; });
                return domain.Area();
            }
    };

}
