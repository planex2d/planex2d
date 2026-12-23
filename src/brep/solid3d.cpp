// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/solid3d.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>

#include "planex/brep/face3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/core/bbox.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    bool Shell3d::IsClosed(const Shape3d &shape) const {
        for (const auto &[e, u] : shape.EdgeUses(*this))
            if (u.size() % 2 == 1)
                return false;
        return true;
    }

    BBox3 Shell3d::Box(const Shape3d &shape) const {
        BBox3 box;
        for (const OrientedFace &o : faces)
            box.Grow(shape.Faces()[o.face].TightBox());
        return box;
    }

    namespace {

        Vector3 MiddleOf(const Shell3d &shell, const Shape3d &shape) {
            Vector3 c{0.0, 0.0, 0.0};
            for (const OrientedFace &o : shell.faces) {
                const Face3d &face = shape.Faces()[o.face];
                const BBox box = face.Domain().Box();
                c = c + ToXYZ(face.Map(), {0.5 * (box.x0 + box.x1), 0.5 * (box.y0 + box.y1)});
            }
            return c * (1.0 / (double)shell.faces.size());
        }

    }

    // the divergence theorem: the flux of (p - c) / 3 out through the faces, c the faces' middles' mean. Its size bound
    // from |p - c|, not from the flux: on a plane through c the flux is only rounding
    double Shell3d::SignedVolume(const Shape3d &shape) const {
        const Vector3 c = MiddleOf(*this, shape);
        double v = 0.0;
        for (const OrientedFace &o : faces) {
            const Face3d &face = shape.Faces()[o.face];
            const double size = face.Largest([&](const Vector3 &p, const Vector3 &) { return Norm(p - c); }) / 3.0;
            const double x = face.Integrate([&](const Vector3 &p, const Vector3 &n) { return Dot(p - c, n) / 3.0; }, size);
            v += o.isReversed ? -x : x;
        }
        return v;
    }

    bool Shell3d::IsFacingOut(const Shape3d &shape) const {
        const Vector3 c = MiddleOf(*this, shape);
        double v = 0.0, open = 0.0;
        for (const OrientedFace &o : faces) {
            const Face3d &face = shape.Faces()[o.face];
            const double size = face.Largest([&](const Vector3 &p, const Vector3 &) { return Norm(p - c); }) / 3.0;
            const auto [x, off] = face.IntegrateRoughly([&](const Vector3 &p, const Vector3 &n) { return Dot(p - c, n) / 3.0; }, size);
            v += o.isReversed ? -x : x;
            open += off;
        }
        return std::abs(v) > open ? v > 0.0 : SignedVolume(shape) > 0.0;
    }

    std::optional<double> Shell3d::Volume(const Shape3d &shape) const {
        if (!IsClosed(shape))
            return std::nullopt;
        return SignedVolume(shape);
    }

    // the shell of the largest volume (never by the boxes alone: a B-spline face's is a bound, a cavity's may be the larger), where its box
    // holds the others' vertices within rounding (a cavity may touch the shell where that reaches its box)
    std::optional<uint32_t> Solid3d::Outer(const Shape3d &shape, std::vector<double> volumes) const {
        if (shells.size() == 1)
            return shells[0].shell;
        for (double &v : volumes)
            v = std::abs(v);
        const size_t outer = (size_t)(std::max_element(volumes.begin(), volumes.end()) - volumes.begin());
        BBox3 box = shape.Shells()[shells[outer].shell].Box(shape);
        const double tol = Tol(std::max(Norm(box.lo), Norm(box.hi)));
        box.lo = box.lo - Vector3{tol, tol, tol};
        box.hi = box.hi + Vector3{tol, tol, tol};
        for (size_t k = 0; k < shells.size(); ++k) {
            if (k == outer)
                continue;
            for (const auto &[e, u] : shape.EdgeUses(shape.Shells()[shells[k].shell]))
                for (const uint32_t v : {shape.Edges()[e].start, shape.Edges()[e].end})
                    if (!box.Holds(shape.Vertices()[v].point))
                        return std::nullopt;
        }
        return shells[outer].shell;
    }

    // the voids face into their cavities
    std::vector<Shell3d> Solid3d::Boundary(const Shape3d &shape) const {
        std::vector<Shell3d> out;
        for (const OrientedShell &l : shells) {
            out.push_back(shape.Shells()[l.shell]);
            if (l.isReversed)
                for (OrientedFace &f : out.back().faces)
                    f.isReversed = !f.isReversed;
        }
        return out;
    }

    std::optional<double> Solid3d::Volume(const Shape3d &shape) const {
        static Timer timing("planex brep volume");
        Region timed(timing);
        double v = 0.0;
        for (const OrientedShell &l : shells) {
            const std::optional<double> x = shape.Shells()[l.shell].Volume(shape);
            if (!x)
                return std::nullopt;
            v += l.isReversed ? -*x : *x;
        }
        return v;
    }

}
