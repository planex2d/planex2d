// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <TDF_Label.hxx>
#include <TopoDS_Shape.hxx>
#include <XCAFDoc_ShapeTool.hxx>

#include "planex/assembly/placements.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/objectid.hpp"
#include "planex/integrations/netgenocc/shape3.hpp"

namespace planex2d {

    using ShapeNames = std::vector<std::pair<TopoDS_Shape, std::string>>;

    // parts placed as instances under constraints between their elements; each instance holds its part as it was last
    // read (in the part's own coordinates), a reference names an element by the instance's id and the element's id in
    // its part (pin1.Pad.1.Face.2)
    class Assembly3 {
        public:
            // a sub-assembly is rigid: its placed instances as one part; itself, one or none, kept for the file's structure
            struct Instance {
                std::string id;
                Shape3 part;
                std::vector<Assembly3> sub;
            };

            const std::string &Id() { return id.Get(); }
            void SetId(std::string s) { id.id = std::move(s); }
            const std::vector<Instance> &Instances() const { return instances; }
            const std::vector<std::string> &ConstraintIds() const { return constraintIds; }
            size_t InstanceAt(const std::string &instance) const;
            size_t Dof() { return placements.Analyze().dof; }
            std::vector<std::string> Redundant();
            std::vector<std::vector<assembly::InstanceMotion>> FreeMotions() { return placements.FreeMotions(); }

            void Add(const std::string &instance, const Shape3 &part, const Assembly3 *sub, const AxisSystem &at);
            void Constrain(const std::string &a, const std::string &b, assembly::Kind kind, double value, assembly::Orientation orientation,
                           const std::string &constraint, const std::optional<Vector3> &along);
            void Update(const std::vector<Shape3> &parts, const std::vector<const Assembly3 *> &subs,
                        const std::vector<std::pair<std::string, double>> &values, size_t steps);
            void Replace(const std::vector<size_t> &replaced, const Shape3 &part, const Assembly3 *sub);
            void Place(const std::vector<size_t> &moved, const std::vector<AxisSystem> &at, bool respectConstraints);
            void Translate(const std::vector<size_t> &moved, const Vector3 &d, bool respectConstraints);
            void Rotate(const std::vector<size_t> &moved, const Axis &axis, double degrees, bool respectConstraints);
            AxisSystem PlacementOf(size_t i) const;
            Shape3 Placed(size_t i) const;
            Shape3 Exported(const std::vector<std::vector<size_t>> &groups) const;
            TDF_Label Label(const Handle(XCAFDoc_ShapeTool) &tool, double scale, ShapeNames &names) const;
            void WriteStep(const std::string &path, double scale) const;

        private:
            ObjectId id{"Assembly"};
            std::vector<Instance> instances;
            assembly::Placements placements;
            std::vector<assembly::Constraint> written;
            std::vector<std::array<std::string, 2>> references;
            std::vector<std::string> constraintIds;

            std::pair<size_t, TopoDS_Shape> ElementAt(const std::string &reference) const;
            std::vector<assembly::Constraint> Resolved() const;
            void Resize();
            std::string NextConstraintId(assembly::Kind kind) const;
    };

}
