// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/assembly/system.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

namespace planex2d::assembly {

    namespace {

        constexpr const char *primitiveNames[] = {"vertex", "line edge", "circle edge", "plane face", "cylinder face", "cone face", "sphere face"};
        constexpr const char *kindNames[] = {"Concentric", "Coincident", "Contact", "Distance", "Angle", "Parallel", "Perpendicular", "Fix", "FixX", "FixY", "FixZ"};

        std::string PairText(const Constraint &c) {
            return std::string(kindNames[(int)c.kind]) + " of a " + primitiveNames[(int)c.refs[0].primitive] + " and a " +
                   primitiveNames[(int)c.refs[1].primitive];
        }

        void Swap(Constraint &c) {
            std::swap(c.instances[0], c.instances[1]);
            std::swap(c.refs[0], c.refs[1]);
        }

        // Contact's order: a sphere, a cylinder or circle, a cone, a plane
        int ContactRank(const Reference &r) {
            switch (r.primitive) {
                case Primitive::Sphere:
                    return 0;
                case Primitive::Cylinder:
                case Primitive::Circle:
                    return 1;
                case Primitive::Cone:
                    return 2;
                case Primitive::Plane:
                    return 3;
                default:
                    return -1;
            }
        }

        void CheckContact(const Constraint &c) {
            const Reference &a = c.refs[0], &b = c.refs[1];
            if (ContactRank(a) < 0 || ContactRank(b) < 0)
                throw std::invalid_argument(PairText(c) + ": Contact takes a plane, cylinder, cone or sphere face, or a circle edge");
            if ((a.primitive == Primitive::Cone) != (b.primitive == Primitive::Cone))
                throw std::invalid_argument(PairText(c) + ": a cone touches only a cone (a taper)");
            if (a.primitive == Primitive::Cone && std::abs(a.halfAngle - b.halfAngle) > 1e-9)
                throw std::invalid_argument(PairText(c) + ": the cones' half angles differ (" + NumberText(Degrees(a.halfAngle)) + " and " +
                                            NumberText(Degrees(b.halfAngle)) + " degrees)");
            if (b.primitive == Primitive::Plane && a.primitive != Primitive::Plane && !a.convex)
                throw std::invalid_argument(PairText(c) + ": a hole touches no plane");
            if (b.primitive != Primitive::Plane && !a.convex && !b.convex)
                throw std::invalid_argument(PairText(c) + ": two holes do not touch");
        }

    }

    // the references in the order the rows take them; what no constraint of its kind takes raises
    void System::Add(Constraint c) {
        const Reference &a = c.refs[0], &b = c.refs[1];
        switch (c.kind) {
            case Kind::Concentric:
                if (!a.IsAxial() || !b.IsAxial())
                    throw std::invalid_argument(PairText(c) + ": Concentric takes two axes: a cylinder or cone face, a line or circle edge");
                break;
            case Kind::Coincident:
            case Kind::Distance:
                if (a.LocusOf() > b.LocusOf())
                    Swap(c);
                break;
            case Kind::Contact:
                if (ContactRank(a) > ContactRank(b))
                    Swap(c);
                CheckContact(c);
                break;
            case Kind::Angle:
            case Kind::Parallel:
            case Kind::Perpendicular:
                if (!a.IsDirected() || !b.IsDirected())
                    throw std::invalid_argument(PairText(c) + ": " + kindNames[(int)c.kind] +
                                                " takes directions: a plane, cylinder or cone face, a line or circle edge");
                break;
            case Kind::Fix:
                break;
            case Kind::FixX:
                c.along = {1.0, 0.0, 0.0};
                break;
            case Kind::FixY:
                c.along = {0.0, 1.0, 0.0};
                break;
            case Kind::FixZ:
                c.along = {0.0, 0.0, 1.0};
                break;
        }
        if (c.kind == Kind::Distance && !(c.value >= 0.0 && std::isfinite(c.value)))
            throw std::invalid_argument("Distance: the distance is a length, 0 or more (" + NumberText(c.value) + ")");
        if (c.kind == Kind::Angle && !(c.value >= 0.0 && c.value <= std::numbers::pi))
            throw std::invalid_argument("Angle: the angle is between 0 and 180 degrees (" + NumberText(Degrees(c.value)) + ")");
        constraints.push_back(c);
    }

    Sense System::SenseOf(const Constraint &c, const std::vector<double> &values) const {
        const Pose a = Pose::At(values, c.instances[0] * poseSize), b = Pose::At(values, c.instances[1] * poseSize);
        Sense s;
        if (c.orientation != Orientation::Auto)
            s.direction = c.orientation == Orientation::Same ? 1.0 : -1.0;
        else if (Dot(a.Rotated(c.refs[0].direction), b.Rotated(c.refs[1].direction)) < 0.0)
            s.direction = -1.0;
        if (c.kind == Kind::Contact && c.refs[0].primitive == Primitive::Plane)
            s.direction = -1.0;
        if (c.kind == Kind::Contact && c.refs[0].primitive == Primitive::Cone)
            s.direction = 1.0;
        if (c.refs[1].LocusOf() == Locus::Plane && Dot(a.Placed(c.refs[0].point) - b.Placed(c.refs[1].point), b.Rotated(c.refs[1].direction)) < 0.0)
            s.side = -1.0;
        return s;
    }

    void System::Build(const std::vector<double> &values) {
        const size_t n = Count();
        rows.assign(n, 0);
        indices.assign(n, {});
        blocks.assign(n, {});
        senses.assign(constraints.size(), {});
        for (size_t c = 0; c < constraints.size(); ++c) {
            const Constraint &k = constraints[c];
            if (k.HoldsWhole())
                continue;
            if (k.IsFix()) {
                for (size_t j = 0; j < poseSize; ++j)
                    indices[c].push_back(k.instances[0] * poseSize + j);
                continue;
            }
            senses[c] = SenseOf(k, values);
            for (size_t i : k.instances)
                for (size_t j = 0; j < poseSize; ++j)
                    indices[c].push_back(i * poseSize + j);
        }
        for (size_t i = 0; i < instances; ++i)
            for (size_t k = 3; k < poseSize; ++k)
                indices[constraints.size() + i].push_back(i * poseSize + k);
        cs::active = 0;
        std::vector<cs::Dual> u, r;
        for (size_t c = 0; c < n; ++c) {
            if (indices[c].empty())
                continue;
            u.clear();
            for (size_t k : indices[c])
                u.push_back(cs::Dual(values[k]));
            r.clear();
            Residuals(c, u, r);
            rows[c] = r.size();
            blocks[c] = {RowBlock{rows[c], indices[c]}};
        }
    }

    void System::Hold(const std::vector<double> &values) {
        held.assign(constraints.size(), {});
        for (size_t c = 0; c < constraints.size(); ++c) {
            const Constraint &k = constraints[c];
            if (!k.IsFix())
                continue;
            const Pose p = Pose::At(values, k.instances[0] * poseSize);
            held[c] = {p.Unrotated(k.along), Dot(p.t, k.along)};
        }
    }

    void System::Evaluate(size_t c, const std::vector<double> &x, double *r, double *J) const {
        const std::vector<size_t> &idx = indices[c];
        cs::active = idx.size();
        thread_local std::vector<cs::Dual> u, res;
        u.clear();
        for (size_t k = 0; k < idx.size(); ++k) {
            u.push_back(cs::Dual(x[idx[k]]));
            u.back().g[k] = 1.0;
        }
        res.clear();
        Residuals(c, u, res);
        for (size_t i = 0; i < res.size(); ++i) {
            r[i] = res[i].v;
            for (size_t k = 0; k < idx.size(); ++k)
                J[i * idx.size() + k] = res[i].g[k];
        }
    }

}
