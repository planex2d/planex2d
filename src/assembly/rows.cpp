// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include <array>
#include <cmath>
#include <numbers>

#include "planex/assembly/system.hpp"
#include "planex/core/axissystem.hpp"

namespace planex2d::assembly {

    namespace {

        using cs::Dual, cs::DualVector3;

        // a reference where its instance stands: its point, its direction and two unit directions across that
        struct Placed {
            DualVector3 point, direction;
            std::array<DualVector3, 2> across;
        };

        Placed PlacedOf(const DualPose &pose, const Reference &r) {
            const AxisSystem a = AxesAlong(Vector3{}, r.IsDirected() ? r.direction : Vector3{0.0, 0.0, 1.0});
            return {pose.Placed(r.point), pose.Rotated(r.direction), {pose.Rotated(a.XDirection()), pose.Rotated(a.YDirection())}};
        }

        void ParallelRows(const Placed &a, const Placed &b, double size, std::vector<Dual> &r) {
            r.push_back(Dot(a.direction, b.across[0]) * Dual(size));
            r.push_back(Dot(a.direction, b.across[1]) * Dual(size));
        }

        void OnLineRows(const DualVector3 &p, const Placed &line, std::vector<Dual> &r) {
            r.push_back(Dot(p - line.point, line.across[0]));
            r.push_back(Dot(p - line.point, line.across[1]));
        }

        void SamePointRows(const DualVector3 &p, const DualVector3 &q, std::vector<Dual> &r) {
            const DualVector3 d = p - q;
            r.push_back(d.x);
            r.push_back(d.y);
            r.push_back(d.z);
        }

        Dual OffLine(const DualVector3 &p, const Placed &line) {
            const Dual a = Dot(p - line.point, line.across[0]), b = Dot(p - line.point, line.across[1]);
            return Sqrt(a * a + b * b);
        }

        Dual Height(const DualVector3 &p, const Placed &plane) { return Dot(p - plane.point, plane.direction); }

        void CoincidentRows(const Constraint &k, const Placed &a, const Placed &b, double size, std::vector<Dual> &r) {
            const Locus la = k.refs[0].LocusOf(), lb = k.refs[1].LocusOf();
            if (lb == Locus::Point)
                return SamePointRows(a.point, b.point, r);
            if (lb == Locus::Line) {
                if (la == Locus::Line)
                    ParallelRows(a, b, size, r);
                return OnLineRows(a.point, b, r);
            }
            if (la == Locus::Line)
                r.push_back(Dot(a.direction, b.direction) * Dual(size));
            if (la == Locus::Plane)
                ParallelRows(a, b, size, r);
            r.push_back(Height(a.point, b));
        }

        // a distance of 0 between points or lines: their coincidence, the length has no derivative there
        void DistanceRows(const Constraint &k, const Sense &s, const Placed &a, const Placed &b, double size, std::vector<Dual> &r) {
            const Locus la = k.refs[0].LocusOf(), lb = k.refs[1].LocusOf();
            if (lb == Locus::Plane) {
                if (la == Locus::Line)
                    r.push_back(Dot(a.direction, b.direction) * Dual(size));
                if (la == Locus::Plane)
                    ParallelRows(a, b, size, r);
                r.push_back(Height(a.point, b) - Dual(s.side * k.value));
                return;
            }
            if (la == Locus::Line)
                ParallelRows(a, b, size, r);
            if (k.value == 0.0)
                return lb == Locus::Point ? SamePointRows(a.point, b.point, r) : OnLineRows(a.point, b, r);
            r.push_back((lb == Locus::Point ? Norm(a.point - b.point) : OffLine(a.point, b)) - Dual(k.value));
        }

        // round surfaces touching at a radius of 0 share their centre or axis: the length has no derivative there
        void ContactRows(const Constraint &k, const Placed &a, const Placed &b, double size, std::vector<Dual> &r) {
            const Reference &ra = k.refs[0], &rb = k.refs[1];
            if (rb.primitive == Primitive::Plane) {
                if (ra.primitive == Primitive::Plane) {
                    ParallelRows(a, b, size, r);
                    r.push_back(Height(a.point, b));
                    return;
                }
                if (ra.primitive != Primitive::Sphere)
                    r.push_back(Dot(a.direction, b.direction) * Dual(size));
                r.push_back(Height(a.point, b) - Dual(ra.radius));
                return;
            }
            if (ra.primitive == Primitive::Cone) {
                ParallelRows(a, b, size, r);
                OnLineRows(a.point, b, r);
                r.push_back(Dot(a.point - b.point, b.direction));
                return;
            }
            const double radius = ContactRadius(ra, rb);
            if (rb.primitive == Primitive::Sphere) {
                if (radius == 0.0)
                    return SamePointRows(a.point, b.point, r);
                r.push_back(Norm(a.point - b.point) - Dual(radius));
                return;
            }
            if (ra.primitive != Primitive::Sphere)
                ParallelRows(a, b, size, r);
            if (radius == 0.0)
                return OnLineRows(a.point, b, r);
            r.push_back(OffLine(a.point, b) - Dual(radius));
        }

        // every point keeps its coordinate along the direction: the part's direction that pointed along it still does, and
        // the translation along it stays
        void FixRows(const Vector3 &along, const Held &h, const DualPose &pose, double size, std::vector<Dual> &r) {
            const AxisSystem a = AxesAlong(Vector3{}, along);
            const DualVector3 d = pose.Rotated(h.inPart);
            r.push_back(Dot(d, cs::DualOf(a.XDirection())) * Dual(size));
            r.push_back(Dot(d, cs::DualOf(a.YDirection())) * Dual(size));
            r.push_back(Dot(pose.t, cs::DualOf(along)) - Dual(h.coordinate));
        }

        // a line's angle to a plane is to the plane itself, 90 degrees less than to its normal, the plane's direction
        bool LineAndPlane(const Constraint &k) { return (k.refs[0].primitive == Primitive::Plane) != (k.refs[1].primitive == Primitive::Plane); }

        // at 0 and 180 degrees between the directions the cosine has no derivative: the directions parallel
        void AngleRows(const Constraint &k, const Sense &s, const Placed &a, const Placed &b, double size, std::vector<Dual> &r) {
            const double between = LineAndPlane(k) ? std::numbers::pi / 2.0 - k.value : k.value;
            if (between == 0.0 || between == std::numbers::pi)
                return ParallelRows(a, b, size, r);
            r.push_back((Dot(a.direction, b.direction) - Dual(s.direction * std::cos(between))) * Dual(size));
        }

    }

    void System::Residuals(size_t c, const std::vector<Dual> &u, std::vector<Dual> &r) const {
        if (c >= constraints.size()) {
            r.push_back((u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + u[3] * u[3] - Dual(1.0)) * Dual(size));
            return;
        }
        const Constraint &k = constraints[c];
        if (k.HoldsWhole())
            return;
        if (k.IsFix())
            return FixRows(k.along, held[c], DualPose::At(u, 0), size, r);
        const Placed a = PlacedOf(DualPose::At(u, 0), k.refs[0]), b = PlacedOf(DualPose::At(u, poseSize), k.refs[1]);
        switch (k.kind) {
            case Kind::Concentric:
                ParallelRows(a, b, size, r);
                return OnLineRows(a.point, b, r);
            case Kind::Coincident:
                return CoincidentRows(k, a, b, size, r);
            case Kind::Contact:
                return ContactRows(k, a, b, size, r);
            case Kind::Distance:
                return DistanceRows(k, senses[c], a, b, size, r);
            case Kind::Angle:
                return AngleRows(k, senses[c], a, b, size, r);
            case Kind::Parallel:
            case Kind::Perpendicular:
                if ((k.kind == Kind::Parallel) != LineAndPlane(k))
                    return ParallelRows(a, b, size, r);
                r.push_back(Dot(a.direction, b.direction) * Dual(size));
                return;
            case Kind::Fix:
            case Kind::FixX:
            case Kind::FixY:
            case Kind::FixZ:
                return;
        }
    }

}
