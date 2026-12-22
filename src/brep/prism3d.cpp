// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/prism3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/part3d.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/config.hpp"

namespace planex2d {

    namespace {

        // px3's bound on OCC (prism.cpp): OCC's Precision::Confusion
        constexpr double confusion = 1e-7;

        std::array<Vector3, 4> CornersOf(const Face &face) {
            const BBox b = face.Box();
            const AxisSystem &axes = face.Axes();
            return {axes.ToXYZ({b.x0, b.y0}), axes.ToXYZ({b.x1, b.y0}), axes.ToXYZ({b.x1, b.y1}), axes.ToXYZ({b.x0, b.y1})};
        }

    }

    // px3's checks on OCC (PrismCall::Check), its messages
    void Prism3d::Check(bool hasTarget) const {
        const bool isEndGiven = reach != Until::No || plane || surface;
        if (length && isEndGiven)
            throw std::invalid_argument(call + ": give a length or until=, not both");
        const double first = length.value_or(0.0);
        if (!std::isfinite(first) || !std::isfinite(length2) || first < 0.0 || length2 < 0.0)
            throw std::invalid_argument(call + "(length, length2): lengths are finite and not negative, got " + std::to_string(first) + " and " +
                                        std::to_string(length2));
        if (!isEndGiven && first + length2 <= 0.0)
            throw std::invalid_argument(call + ": give a length or until=, e.g. " + call + "(..., 3)");
        if (!std::isfinite(offset))
            throw std::invalid_argument(call + "(offset=): the offset is finite, got " + std::to_string(offset));
        if (offset != 0.0 && !isEndGiven)
            throw std::invalid_argument(call + "(offset=): offset= moves the end given by until=; with a length, give the length it adds up to");
        if (!hasTarget && reach != Until::No)
            throw std::invalid_argument(call + "(until=px." + (reach == Until::First ? "first" : "last") +
                                        "): a Pad has no target to reach; until= is a px.Plane, a flat face or a planex object (px.Pocket takes "
                                        "px.first and px.last)");
    }

    std::pair<double, double> Prism3d::TravelTo(const AxisSystem &end, const Face &face) const {
        const Vector3 n = end.Normal();
        const double slope = slant ? Dot(*slant, n) : Sense() * Dot(face.Axes().Normal(), n);
        if (std::abs(slope) <= 1e-9)
            throw std::invalid_argument(call + "(until=): dir runs parallel to the plane, which it never reaches; give a dir that crosses it");
        double nearest = std::numeric_limits<double>::infinity(), farthest = -nearest;
        for (const Vector3 &p : CornersOf(face)) {
            const double t = Dot(end.Origin() - p, n) / slope;
            nearest = std::min(nearest, t);
            farthest = std::max(farthest, t);
        }
        if (nearest <= confusion)
            throw std::invalid_argument(call + "(until=): the plane does not lie ahead of the whole profile along dir (it meets the profile's bounding "
                                               "box); move the plane or turn dir around with reverse=True");
        return {nearest, farthest};
    }

    // a plane square to the prism is a length; a tilted one cuts a prism twice as long: the far side a box, its face on the
    // plane the end cap
    Shape3d Prism3d::EndedAt(const AxisSystem &given, const Face &face) const {
        const Vector3 dir = Direction(face);
        const Vector3 beyond = Dot(dir, given.Normal()) < 0.0 ? given.Normal() * -1.0 : given.Normal();
        AxisSystem end = given;
        end.Translate(beyond * offset);
        std::pair<double, double> travel;
        try {
            travel = TravelTo(end, face);
        } catch (const std::invalid_argument &) {
            if (offset == 0.0)
                throw;
            throw std::invalid_argument(call + "(until=, offset=" + std::to_string(offset) + "): the end offset from the plane does not lie ahead of "
                                                                                           "the whole profile along dir; give a smaller offset");
        }
        const auto [nearest, farthest] = travel;
        if (farthest - nearest <= Tol(farthest))
            return Extruded(face, farthest, length2);
        const Shape3d prism = Extruded(face, 2.0 * farthest, length2);
        BBox3 reach;
        for (const Vector3 &p : CornersOf(face)) {
            reach.Grow(p - dir * length2);
            reach.Grow(p + dir * 2.0 * farthest);
        }
        const double size = 4.0 * Norm(reach.hi - reach.lo);
        const Vector3 middle = (reach.lo + reach.hi) * 0.5, onPlane = middle + beyond * Dot(end.Origin() - middle, beyond);
        const AxisSystem along = AxesAlong(onPlane, beyond);
        const AxisSystem corner(onPlane - (along.XDirection() + along.YDirection()) * (0.5 * size), beyond, along.XDirection());
        Shape3d farSide = BoxSolid(corner, size, size, size);
        const Properties &profile = face.Props();
        farSide.SetFaceProps(0, profile ? ChangedProperties(nullptr, [&](ShapeProperties &q) {
            q.col = profile->col;
            q.maxh = profile->maxh;
        }) : nullptr);
        Shape3d out = Subtract(prism, farSide);
        if (out.Solids().size() != 1)
            throw std::runtime_error(call + "(until=): the prism cut at the plane is not one solid");
        out.SetSolidProps(0, prism.Solids()[0].props);
        return out;
    }

    // a prism through the face's reach, split by the face: the piece holding the start cap (px.last: the prism less the
    // piece holding the end cap), its end the face's piece with the profile's colour and maxh as a tilted plane's end cap
    Shape3d Prism3d::EndedOn(const Shape3d &end, const Face &face) const {
        if (offset != 0.0)
            throw std::invalid_argument(call + "(until=, offset=): offset= with a curved face is not available yet");
        BBox3 all;
        for (const Face3d &f : end.Faces())
            all.Grow(f.Box());
        for (const Vector3 &p : CornersOf(face))
            all.Grow(p);
        Shape3d cutter = end;
        const Properties &profile = face.Props();
        for (uint32_t f = 0; f < (uint32_t)cutter.Faces().size(); ++f)
            cutter.SetFaceProps(f, profile ? ChangedProperties(nullptr, [&](ShapeProperties &q) {
                q.col = profile->col;
                q.maxh = profile->maxh;
            }) : nullptr);
        const Shape3d prism = Extruded(face, 2.0 * Norm(all.hi - all.lo), length2);
        const uint32_t endCap = (uint32_t)prism.Faces().size() - 1;
        for (SplitPiece &piece : CutPieces(prism, cutter, call + "(until=)")) {
            const bool isEnd = reach == Until::Last ? piece.faces.back() == endCap : piece.faces.front() == 0;
            if (!isEnd)
                continue;
            if (piece.side == 0 || piece.shape.Solids().size() != 1)
                break;
            if (reach != Until::Last)
                return std::move(piece.shape);
            Shape3d out = Subtract(prism, piece.shape);
            if (out.Solids().size() != 1)
                break;
            return out;
        }
        throw std::invalid_argument(call + "(until=): the face does not cut the prism across; give a face the whole profile reaches along dir");
    }

    Shape3d Prism3d::Of(const Face &face) const {
        if (surface)
            return EndedOn(*surface, face);
        if (plane)
            return EndedAt(*plane, face);
        return Extruded(face, length.value_or(0.0), length2);
    }

    Shape3d Prism3d::Extruded(const Face &face, double ahead, double back) const {
        if (slant)
            return SlantedSolid(face, *slant * -back, *slant * ahead);
        return ExtrudedSolid(face, face.Axes(), Sense() * ahead, -Sense() * back, true);
    }

    // px3's on OCC (ReachedFace): each face's piece inside a prism long enough to leave the target, by its area and
    // center; a piece whose face runs along the prism (a side wall, a bore) is no end
    uint32_t Prism3d::Reached(const Face &face, const Shape3d &target) const {
        const AxisSystem &axes = face.Axes();
        const Vector3 dir = Direction(face);
        BBox3 all;
        for (const Face3d &f : target.Faces())
            all.Grow(f.Box());
        for (const Vector3 &p : CornersOf(face))
            all.Grow(p);
        Shape3d marked = target;
        for (uint32_t f = 0; f < (uint32_t)marked.Faces().size(); ++f)
            marked.SetFaceProps(f, ChangedProperties(nullptr, [&](ShapeProperties &q) { q.id = std::to_string(f); }));
        const double far = 2.0 * Norm(all.hi - all.lo);
        const Part3d inside(Intersect(marked, slant ? Extruded(face, far, length2) : ExtrudedSolid(face, axes, Sense() * far, -Sense() * length2)), "");
        std::vector<double> mass(target.Faces().size(), 0.0);
        std::vector<Vector3> first(target.Faces().size(), Vector3{});
        for (uint32_t i = 0; i < inside.Count(Kind3d::Face); ++i)
            if (const Properties &p = inside.Props(Kind3d::Face, i); p && p->id) {
                const size_t f = std::stoul(*p->id);
                const Moments3d m = inside.MomentsAt(Kind3d::Face, i);
                mass[f] += m.mass;
                first[f] = first[f] + m.center * m.mass;
            }
        const bool isFirst = reach == Until::First;
        const double least = 1e-9 * face.Area();
        std::optional<uint32_t> found;
        double best = 0.0;
        for (uint32_t f = 0; f < (uint32_t)mass.size(); ++f) {
            if (mass[f] <= least)
                continue;
            const Vector3 c = first[f] * (1.0 / mass[f]);
            const Face3d &onto = target.Faces()[f];
            const Vector3 n = onto.NormalAt(onto.UVOf(c));
            if (Norm(n) > 0.0 && std::abs(Dot(Normalized(n), dir)) <= 1e-9)
                continue;
            const double height = Sense() * Dot(c - axes.Origin(), axes.Normal());
            if (height <= confusion || (found && (isFirst ? height >= best : height <= best)))
                continue;
            found = f;
            best = height;
        }
        if (!found)
            throw std::invalid_argument(call + "(until=px." + (isFirst ? "first" : "last") +
                                        "): the prism meets no face of the target ahead of the profile; check dir and the profile's place");
        return *found;
    }

}
