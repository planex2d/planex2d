// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/assembly/placements.hpp"
#include "planex/brep/part3d.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/objectid.hpp"

namespace planex2d {

    // parts placed as instances under constraints between their elements; each instance holds its part as it was last
    // read (in the part's own coordinates), a reference names an element by the instance's id and the element's id in
    // its part (pin1.Pad.1.Face.2). Instances of one part share it
    class Assembly3d {
        public:
            // a sub-assembly is rigid: its placed instances as one part; itself, or none, kept for the file's structure
            struct Item {
                std::shared_ptr<const Part3d> part;
                std::shared_ptr<const Assembly3d> sub;
            };
            struct Instance {
                std::string id;
                Item item;
            };
            // the structure as a file writes it: a part or placed products, each after those it is made of, the assembly's
            // own the last; a part used at several levels is one
            struct Product {
                struct Component {
                    size_t product;
                    std::string name;
                    AxisSystem at;
                };
                std::string name;
                std::shared_ptr<const Part3d> part;
                std::vector<Component> components;
            };

            const std::string &Id() { return id.Get(); }
            void SetId(std::string s) { id.id = std::move(s); }
            const std::vector<Instance> &Instances() const { return instances; }
            const std::vector<std::string> &ConstraintIds() const { return constraintIds; }
            size_t InstanceAt(const std::string &instance) const;
            size_t Dof() { return placements.Analyze().dof; }
            std::vector<std::string> Redundant();
            std::vector<std::vector<assembly::InstanceMotion>> FreeMotions() { return placements.FreeMotions(); }

            void Add(const std::string &instance, const Item &item, const AxisSystem &at);
            void Constrain(const std::string &a, const std::string &b, assembly::Kind kind, double value, assembly::Orientation orientation,
                           const std::string &constraint, const std::optional<Vector3> &along);
            void Update(const std::vector<Item> &items, const std::vector<std::pair<std::string, double>> &values, size_t steps);
            void Replace(const std::vector<size_t> &replaced, const Item &item);
            void Place(const std::vector<size_t> &moved, const std::vector<AxisSystem> &at, bool respectConstraints);
            void Translate(const std::vector<size_t> &moved, const Vector3 &d, bool respectConstraints);
            void Rotate(const std::vector<size_t> &moved, const Axis &axis, double degrees, bool respectConstraints);
            AxisSystem PlacementOf(size_t i) const;
            Part3d Placed(size_t i) const;
            Part3d Exported(const std::vector<std::vector<size_t>> &groups) const;
            std::vector<Product> Products() const;

        private:
            ObjectId id{"Assembly"};
            std::vector<Instance> instances;
            assembly::Placements placements;
            std::vector<assembly::Constraint> written;
            std::vector<std::array<std::string, 2>> references;
            std::vector<std::string> constraintIds;

            std::pair<size_t, assembly::Reference> ElementAt(const std::string &reference) const;
            std::vector<assembly::Constraint> Resolved() const;
            void Resize();
            std::string NextConstraintId(assembly::Kind kind) const;
            // known: the parts and sub-assemblies that have their product already
            size_t AddProducts(std::vector<Product> &products, std::map<const void *, size_t> &known) const;
            Part3d Glued(const std::vector<size_t> &members) const;
    };

}
