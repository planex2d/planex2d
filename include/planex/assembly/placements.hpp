// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/assembly/constraint.hpp"
#include "planex/assembly/pose.hpp"
#include "planex/assembly/system.hpp"
#include "planex/constraint_sketch/analysis.hpp"
#include "planex/constraint_sketch/equations.hpp"
#include "planex/constraint_sketch/solver.hpp"
#include "planex/core/axissystem.hpp"

namespace planex2d::assembly {

    // how an instance moves in a free motion: a slide (its velocity), a turn about an axis, or both (a screw)
    struct InstanceMotion {
        size_t instance = 0;
        std::optional<Vector3> slide;
        std::optional<Axis> turn;
    };

    // the instances' poses under their constraints
    class Placements {
    public:
        System system;
        std::vector<double> values;
        std::vector<char> fixed;

        size_t Add(const Pose &at);
        void Constrain(const Constraint &c);
        void SetConstraints(const std::vector<Constraint> &all);
        Pose PoseOf(size_t i) const { return Pose::At(values, i * poseSize); }
        void Place(size_t i, const Pose &p) { p.Write(values, i * poseSize); }
        void PlaceFreely(size_t i, const Pose &p);
        void Hold() { system.Hold(values); }
        SolveResult Solve();
        SolveResult Drag(const std::vector<size_t> &moved, const std::vector<Pose> &to);
        ConstraintAnalysis Analyze();
        std::vector<std::vector<InstanceMotion>> FreeMotions();
        bool WalkTo(const std::vector<std::pair<size_t, double>> &change, size_t steps, std::vector<std::string> &turnedRound);

    private:
        // the instances placed freely since the last solve
        std::vector<size_t> placed;

        Unknowns UnknownsNow() const;
        void Flip();
        void Normalize();
        std::vector<std::vector<double>> NudgedStarts() const;
        SolveResult Attempt(const std::vector<size_t> &moved, bool held, bool predict, const std::vector<double> *origin);
        SolveResult SolveHolding(const std::vector<size_t> &moved, bool held, bool predict = false, const std::vector<double> *origin = nullptr);
        SolveResult SolveKeepingPlaced(bool predict, const std::vector<double> *origin);
    };

}
