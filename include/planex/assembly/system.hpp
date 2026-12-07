// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <vector>

#include "planex/assembly/constraint.hpp"
#include "planex/assembly/pose.hpp"
#include "planex/constraint_sketch/dual.hpp"
#include "planex/constraint_sketch/equations.hpp"

namespace planex2d::assembly {

    // read where the parts stand when the system is built: direction +1 for the same way, -1 for opposite; side the side
    // of the second reference's plane the first lies on
    struct Sense {
        double direction = 1.0;
        double side = 1.0;
    };

    // a fix along a direction, read where its instance stands (when made, at an Update and after a free placement; a drag
    // keeps it): the part's own direction that points along it, and the instance's coordinate along it
    struct Held {
        Vector3 inPart;
        double coordinate = 0.0;
    };

    // the instances' poses as the solver's unknowns (poseSize each, in their order), the constraints' rows, then one row
    // per instance holding its quaternion at unit length; rows are lengths: a row of directions is multiplied by the size
    class System {
    public:
        std::vector<Constraint> constraints;
        size_t instances = 0;
        double size = 1.0;

        void Add(Constraint c);
        void Build(const std::vector<double> &values);
        void Hold(const std::vector<double> &values);
        size_t Count() const { return constraints.size() + instances; }
        size_t Rows(size_t c) const { return rows[c]; }
        const std::vector<size_t> &Indices(size_t c) const { return indices[c]; }
        const std::vector<RowBlock> &Blocks(size_t c) const { return blocks[c]; }
        void Evaluate(size_t c, const std::vector<double> &x, double *r, double *J) const;
        Sense SenseOf(const Constraint &c, const std::vector<double> &values) const;

    private:
        std::vector<size_t> rows;
        std::vector<std::vector<size_t>> indices;
        std::vector<std::vector<RowBlock>> blocks;
        std::vector<Sense> senses;
        std::vector<Held> held;

        void Residuals(size_t c, const std::vector<cs::Dual> &u, std::vector<cs::Dual> &r) const;
    };

}
