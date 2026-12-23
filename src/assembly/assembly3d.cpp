// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/assembly/assembly3d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tuple>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/reference3d.hpp"
#include "planex/core/config.hpp"
#include "planex/core/disjointsets.hpp"

namespace planex2d {

    namespace {

        using assembly::Kind, assembly::Pose;

        constexpr const char *kindNames[] = {"Concentric", "Coincident", "Contact", "Distance", "Angle", "Parallel", "Perpendicular", "Fix", "FixX", "FixY", "FixZ"};

        // the turn of the axes' directions as a quaternion: its largest part first, the others divided by it
        Pose PoseOf(const AxisSystem &a) {
            const Vector3 &x = a.XDirection(), &y = a.YDirection(), &z = a.Normal();
            const std::array<double, 4> squares{1.0 + x.x + y.y + z.z, 1.0 + x.x - y.y - z.z, 1.0 - x.x + y.y - z.z, 1.0 - x.x - y.y + z.z};
            const size_t largest = (size_t)(std::max_element(squares.begin(), squares.end()) - squares.begin());
            const double part = 0.5 * std::sqrt(squares[largest]), by = 0.25 / part;
            const Vector3 turn{y.z - z.y, z.x - x.z, x.y - y.x}, both{y.z + z.y, z.x + x.z, x.y + y.x};
            if (largest == 0)
                return {a.Origin(), part, turn * by};
            if (largest == 1)
                return {a.Origin(), turn.x * by, {part, both.z * by, both.y * by}};
            if (largest == 2)
                return {a.Origin(), turn.y * by, {both.z * by, part, both.x * by}};
            return {a.Origin(), turn.z * by, {both.y * by, both.x * by, part}};
        }

    }

    size_t Assembly3d::InstanceAt(const std::string &instance) const {
        for (size_t i = 0; i < instances.size(); ++i)
            if (instances[i].id == instance)
                return i;
        throw std::invalid_argument("no instance '" + instance + "' in this assembly");
    }

    std::vector<std::string> Assembly3d::Redundant() {
        const ConstraintAnalysis a = placements.Analyze();
        std::vector<std::string> out;
        for (size_t c = 0; c < constraintIds.size(); ++c)
            if (a.redundant[c])
                out.push_back(constraintIds[c]);
        return out;
    }

    // the instance: the longest instance id in front of the reference and a dot (instance ids may hold dots: Part.1,
    // pin.2); the rest the element's id in its part
    std::pair<size_t, assembly::Reference> Assembly3d::ElementAt(const std::string &reference) const {
        size_t found = instances.size(), length = 0;
        for (size_t i = 0; i < instances.size(); ++i) {
            const std::string &id = instances[i].id;
            if (id.size() > length && reference.size() > id.size() + 1 && reference.starts_with(id) && reference[id.size()] == '.') {
                found = i;
                length = id.size();
            }
        }
        if (found == instances.size())
            throw std::invalid_argument("'" + reference + "' names no instance's element: the instance's id, a dot, then the element's id in "
                                        "its part (pin1.Pad.1.Face.2)");
        const std::string local = reference.substr(length + 1);
        const Part3d &part = *instances[found].item.part;
        for (const Kind3d k : {Kind3d::Face, Kind3d::Edge, Kind3d::Vertex})
            for (uint32_t j = 0; j < part.Count(k); ++j)
                if (part.IdAt(k, j) == local)
                    return {found, ReferenceOf(part, k, j)};
        throw std::invalid_argument("'" + reference + "': the part of " + instances[found].id + " has no face, edge or vertex '" + local + "'");
    }

    std::vector<assembly::Constraint> Assembly3d::Resolved() const {
        std::vector<assembly::Constraint> out = written;
        for (size_t c = 0; c < out.size(); ++c)
            if (!out[c].IsFix())
                for (size_t k = 0; k < 2; ++k) {
                    std::tie(out[c].instances[k], out[c].refs[k]) = ElementAt(references[c][k]);
                }
        return out;
    }

    // the solve's size: as far as a placed part reaches from the origin
    void Assembly3d::Resize() {
        double size = 0.0;
        for (size_t i = 0; i < instances.size(); ++i) {
            const BBox3 box = instances[i].item.part->OrderBox();
            size = std::max(size, Norm(placements.PoseOf(i).t) + Norm(box.hi - box.lo) + std::max(Norm(box.lo), Norm(box.hi)));
        }
        placements.system.size = size > 0.0 ? size : 1.0;
    }

    std::string Assembly3d::NextConstraintId(Kind kind) const {
        for (size_t n = 1;; ++n) {
            const std::string id = std::string(kindNames[(int)kind]) + "." + std::to_string(n);
            if (std::find(constraintIds.begin(), constraintIds.end(), id) == constraintIds.end())
                return id;
        }
    }

    void Assembly3d::Add(const std::string &instance, const Item &item, const AxisSystem &at) {
        for (const Instance &i : instances)
            if (i.id == instance)
                throw std::invalid_argument("an instance '" + instance + "' is in this assembly already: give it another id=");
        instances.push_back({instance, item});
        placements.Add(PoseOf(at));
        Resize();
    }

    // an Angle's value in degrees; a fix names its instance, a Fix along a unit direction holds its coordinates along it;
    // a constraint without a solution with the others changes nothing
    void Assembly3d::Constrain(const std::string &a, const std::string &b, Kind kind, double value, assembly::Orientation orientation,
                              const std::string &constraint, const std::optional<Vector3> &along) {
        const std::string id = constraint.empty() ? NextConstraintId(kind) : constraint;
        if (std::find(constraintIds.begin(), constraintIds.end(), id) != constraintIds.end())
            throw std::invalid_argument("a constraint '" + id + "' is in this assembly already");
        assembly::Constraint c{kind, {}, {}, kind == Kind::Angle ? Radians(value) : value, orientation, along.value_or(Vector3{})};
        std::array<std::string, 2> refs{a, b};
        if (c.IsFix()) {
            c.instances = {InstanceAt(a), InstanceAt(a)};
            refs = {a, a};
        } else {
            for (size_t k = 0; k < 2; ++k)
                std::tie(c.instances[k], c.refs[k]) = ElementAt(refs[k]);
            if (c.instances[0] == c.instances[1])
                throw std::invalid_argument(std::string(kindNames[(int)kind]) + ": both elements belong to " + instances[c.instances[0]].id +
                                            "; a constraint joins two instances");
        }
        const std::vector<double> before = placements.values;
        placements.Constrain(c);
        written.push_back(c);
        references.push_back(refs);
        constraintIds.push_back(id);
        if (placements.Solve().solved)
            return;
        written.pop_back();
        references.pop_back();
        constraintIds.pop_back();
        placements.values = before;
        placements.SetConstraints(written);
        throw std::invalid_argument(std::string(kindNames[(int)kind]) + " '" + id + "': no placement satisfies it with the other constraints; nothing changed");
    }

    // every instance's part read anew and every reference looked up in it by its id, then a walk to the values given (an
    // Angle's in degrees); a reference gone or no solution raises and changes nothing
    void Assembly3d::Update(const std::vector<Item> &items, const std::vector<std::pair<std::string, double>> &values, size_t steps) {
        const std::vector<Instance> partsBefore = instances;
        const std::vector<assembly::Constraint> writtenBefore = written;
        const std::vector<double> at = placements.values;
        const auto restore = [&] {
            instances = partsBefore;
            written = writtenBefore;
            placements.values = at;
            placements.SetConstraints(written);
            Resize();
        };
        for (size_t i = 0; i < instances.size(); ++i)
            instances[i].item = items[i];
        std::vector<std::pair<size_t, double>> change;
        try {
            written = Resolved();
            for (const auto &[id, v] : values) {
                const auto it = std::find(constraintIds.begin(), constraintIds.end(), id);
                if (it == constraintIds.end())
                    throw std::invalid_argument("Update: no constraint '" + id + "' in this assembly");
                const size_t c = (size_t)(it - constraintIds.begin());
                if (written[c].kind != Kind::Distance && written[c].kind != Kind::Angle)
                    throw std::invalid_argument("Update: '" + id + "' is a " + kindNames[(int)written[c].kind] + ", it has no value");
                change.push_back({c, written[c].kind == Kind::Angle ? Radians(v) : v});
            }
            placements.SetConstraints(written);
        } catch (...) {
            restore();
            throw;
        }
        Resize();
        std::vector<std::string> turnedRound;
        if (!placements.WalkTo(change, steps, turnedRound)) {
            restore();
            throw std::invalid_argument("Update: no placement satisfies the constraints; nothing changed");
        }
        for (const auto &[c, v] : change)
            written[c].value = v;
        for (const std::string &what : turnedRound)
            Warning() << "Update: " << what;
    }

    void Assembly3d::Replace(const std::vector<size_t> &replaced, const Item &item) {
        std::vector<Item> items;
        for (const Instance &i : instances)
            items.push_back(i.item);
        for (const size_t i : replaced)
            items[i] = item;
        try {
            Update(items, {}, 1);
        } catch (const std::invalid_argument &e) {
            throw std::invalid_argument(std::string("Replace: ") + e.what());
        }
    }

    // respecting the constraints: as near to the places as they let the instances go, nothing moved without a solution;
    // without: exactly there, and the next solve keeps them there if it can
    void Assembly3d::Place(const std::vector<size_t> &moved, const std::vector<AxisSystem> &at, bool respectConstraints) {
        std::vector<Pose> to;
        for (const AxisSystem &a : at)
            to.push_back(PoseOf(a));
        if (respectConstraints) {
            placements.Drag(moved, to);
            return;
        }
        for (size_t k = 0; k < moved.size(); ++k)
            placements.PlaceFreely(moved[k], to[k]);
        placements.Hold();
    }

    void Assembly3d::Translate(const std::vector<size_t> &moved, const Vector3 &d, bool respectConstraints) {
        std::vector<AxisSystem> at;
        for (size_t i : moved)
            at.push_back(PlacementOf(i).Translate(d));
        Place(moved, at, respectConstraints);
    }

    void Assembly3d::Rotate(const std::vector<size_t> &moved, const Axis &axis, double degrees, bool respectConstraints) {
        std::vector<AxisSystem> at;
        for (size_t i : moved)
            at.push_back(PlacementOf(i).Rotate(axis, degrees));
        Place(moved, at, respectConstraints);
    }

    AxisSystem Assembly3d::PlacementOf(size_t i) const {
        const Pose p = placements.PoseOf(i);
        return AxisSystem(p.t, p.Rotated({0.0, 0.0, 1.0}), p.Rotated({1.0, 0.0, 0.0}));
    }

    Part3d Assembly3d::Placed(size_t i) const {
        const Pose p = placements.PoseOf(i);
        Part3d out = instances[i].item.part->Prefixed(instances[i].id);
        out.Move(RigidMotion::Of(p.w, p.v, p.t));
        return out;
    }

    // two that overlap raise: gluing would cut the overlap out of the first
    Part3d Assembly3d::Glued(const std::vector<size_t> &members) const {
        std::vector<Part3d> parts;
        for (const size_t i : members)
            parts.push_back(Placed(i));
        for (size_t k = 0; k < parts.size(); ++k)
            for (size_t l = k + 1; l < parts.size(); ++l) {
                if (!parts[k].OrderBox().Overlaps(parts[l].OrderBox(), 0.0))
                    continue;
                const Shape3d common = Intersect(parts[k].Shape(), parts[l].Shape());
                if (const double v = common.Solids().empty() ? 0.0 : Part3d(common, "").Measure().volume; v > 0.0)
                    throw std::invalid_argument("ToOCCShape: the glued instances " + instances[members[k]].id + " and " + instances[members[l]].id +
                                                " overlap (by a volume of " + NumberText(v) + "); glued instances may only touch");
            }
        return Part3d::Combined(Combination::Glue, std::move(parts), "");
    }

    // each group (groups sharing an instance as one) glued, the other instances beside them
    Part3d Assembly3d::Exported(const std::vector<std::vector<size_t>> &groups) const {
        DisjointSets sets(instances.size());
        std::vector<char> glued(instances.size(), 0);
        for (const std::vector<size_t> &g : groups)
            for (const size_t i : g) {
                sets.Join(i, g[0]);
                glued[i] = 1;
            }
        std::vector<Part3d> out;
        for (size_t root = 0; root < instances.size(); ++root) {
            if (!glued[root])
                out.push_back(Placed(root));
            else if (sets.Find(root) == root) {
                std::vector<size_t> members;
                for (size_t i = 0; i < instances.size(); ++i)
                    if (glued[i] && sets.Find(i) == root)
                        members.push_back(i);
                out.push_back(Glued(members));
            }
        }
        return Part3d::Combined(Combination::Compound, std::move(out), "");
    }

    std::vector<Assembly3d::Product> Assembly3d::Products() const {
        std::vector<Product> out;
        std::map<const void *, size_t> known;
        AddProducts(out, known);
        return out;
    }

    size_t Assembly3d::AddProducts(std::vector<Product> &products, std::map<const void *, size_t> &known) const {
        Product own{id.id.empty() ? std::string("Assembly") : id.id, nullptr, {}};
        for (size_t i = 0; i < instances.size(); ++i) {
            const Item &item = instances[i].item;
            const void *source = item.sub ? (const void *)item.sub.get() : (const void *)item.part.get();
            auto it = known.find(source);
            if (it == known.end()) {
                size_t made = products.size();
                if (item.sub)
                    made = item.sub->AddProducts(products, known);
                else
                    products.push_back({instances[i].id, item.part, {}});
                it = known.emplace(source, made).first;
            }
            own.components.push_back({it->second, instances[i].id, PlacementOf(i)});
        }
        products.push_back(std::move(own));
        return products.size() - 1;
    }

}
