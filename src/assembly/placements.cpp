// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/assembly/placements.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

#include "planex/core/axissystem.hpp"
#include "planex/core/config.hpp"

namespace planex2d::assembly {

    size_t Placements::Add(const Pose &at) {
        values.resize(values.size() + poseSize);
        fixed.push_back(0);
        system.instances = fixed.size();
        Place(fixed.size() - 1, at);
        return fixed.size() - 1;
    }

    void Placements::Constrain(const Constraint &c) {
        system.Add(c);
        if (c.HoldsWhole())
            fixed[c.instances[0]] = 1;
        system.Hold(values);
    }

    void Placements::SetConstraints(const std::vector<Constraint> &all) {
        system.constraints.clear();
        std::fill(fixed.begin(), fixed.end(), 0);
        for (const Constraint &c : all)
            Constrain(c);
    }

    // a rotation's unknowns count as much as a length a turn of them moves at the size
    Unknowns Placements::UnknownsNow() const {
        Unknowns x(values);
        for (size_t i = 0; i < fixed.size(); ++i)
            for (size_t k = 0; k < poseSize; ++k) {
                x.scale[i * poseSize + k] = k < 3 ? 1.0 : 1.0 / system.size;
                x.fixed[i * poseSize + k] = fixed[i];
            }
        return x;
    }

    // an orientation the parts do not stand in (Same, Opposite, a Contact of planes or cones): the first free instance
    // turned half round about a line across its reference, so the solve starts near it
    void Placements::Flip() {
        for (const Constraint &c : system.constraints) {
            if (c.kind == Kind::Fix || !c.refs[0].IsDirected() || !c.refs[1].IsDirected())
                continue;
            const Sense want = system.SenseOf(c, values);
            const Pose a = PoseOf(c.instances[0]), b = PoseOf(c.instances[1]);
            if (Dot(a.Rotated(c.refs[0].direction), b.Rotated(c.refs[1].direction)) * want.direction >= 0.0)
                continue;
            const size_t side = fixed[c.instances[0]] ? 1 : 0, moving = c.instances[side];
            if (fixed[moving])
                continue;
            const Pose p = PoseOf(moving);
            const Vector3 axis = AxesAlong(Vector3{}, p.Rotated(c.refs[side].direction)).XDirection();
            Place(moving, p.Turned(p.Placed(c.refs[side].point), axis, std::numbers::pi));
        }
    }

    void Placements::Normalize() {
        for (size_t i = 0; i < fixed.size(); ++i) {
            const size_t q = i * poseSize + 3;
            const double n = std::sqrt(values[q] * values[q] + values[q + 1] * values[q + 1] + values[q + 2] * values[q + 2] + values[q + 3] * values[q + 3]);
            for (size_t k = 0; k < 4; ++k)
                values[q + k] /= n;
        }
    }

    // at parallel or square directions a row on them may have no derivative (an Angle's at parallel, an axis held parallel
    // at square), so the solve cannot leave them: starts with the first free instance turned a degree about each line
    // across its direction, through its reference, tried after a failed solve
    std::vector<std::vector<double>> Placements::NudgedStarts() const {
        std::vector<std::vector<double>> out;
        for (const Constraint &c : system.constraints) {
            if (c.kind == Kind::Fix || !c.refs[0].IsDirected() || !c.refs[1].IsDirected())
                continue;
            const Pose a = PoseOf(c.instances[0]), b = PoseOf(c.instances[1]);
            const Vector3 da = a.Rotated(c.refs[0].direction), db = b.Rotated(c.refs[1].direction);
            if (Norm(Cross(da, db)) > 1e-6 && std::abs(Dot(da, db)) > 1e-6)
                continue;
            const size_t side = fixed[c.instances[0]] ? 1 : 0, moving = c.instances[side];
            if (fixed[moving])
                continue;
            const Pose p = PoseOf(moving);
            const AxisSystem across = AxesAlong(Vector3{}, p.Rotated(c.refs[side].direction));
            for (const Vector3 &axis : {across.XDirection(), across.YDirection()}) {
                out.push_back(values);
                p.Turned(p.Placed(c.refs[side].point), axis, Radians(1.0)).Write(out.back(), moving * poseSize);
            }
        }
        return out;
    }

    // held: the moved instances stay where they were put; else a change of theirs counts as much as 10 times that change
    // of another
    SolveResult Placements::Attempt(const std::vector<size_t> &moved, bool held, bool predict, const std::vector<double> *origin) {
        constexpr double pulled = 0.1;
        system.instances = fixed.size();
        Flip();
        system.Build(values);
        Unknowns x = UnknownsNow();
        for (size_t i : moved)
            for (size_t k = 0; k < poseSize; ++k) {
                if (held)
                    x.fixed[i * poseSize + k] = 1;
                else
                    x.scale[i * poseSize + k] *= pulled;
            }
        const SolveResult r = SolveConstraints(system, x, system.size, predict, origin);
        values = std::move(x.value);
        Normalize();
        return r;
    }

    SolveResult Placements::SolveHolding(const std::vector<size_t> &moved, bool held, bool predict, const std::vector<double> *origin) {
        const std::vector<std::vector<double>> nudged = NudgedStarts();
        SolveResult r = Attempt(moved, held, predict, origin);
        for (size_t k = 0; k < nudged.size() && !r.solved; ++k) {
            values = nudged[k];
            r = Attempt(moved, held, predict, origin);
        }
        return r;
    }

    void Placements::PlaceFreely(size_t i, const Pose &p) {
        Place(i, p);
        if (std::find(placed.begin(), placed.end(), i) == placed.end())
            placed.push_back(i);
    }

    // the instances placed freely stay where they were put if the others can follow, else they move as little as the
    // constraints let them (a drag's two tries), else as any other
    SolveResult Placements::SolveKeepingPlaced(bool predict, const std::vector<double> *origin) {
        const std::vector<double> start = values;
        for (bool held : {true, false}) {
            if (placed.empty())
                break;
            const SolveResult r = SolveHolding(placed, held, predict, origin);
            if (r.solved)
                return r;
            values = start;
        }
        return SolveHolding({}, false, predict, origin);
    }

    SolveResult Placements::Solve() {
        const SolveResult r = SolveKeepingPlaced(false, nullptr);
        if (r.solved)
            placed.clear();
        return r;
    }

    SolveResult Placements::Drag(const std::vector<size_t> &moved, const std::vector<Pose> &to) {
        const std::vector<double> before = values;
        for (size_t k = 0; k < moved.size(); ++k)
            Place(moved[k], to[k]);
        const std::vector<double> put = values;
        SolveResult r = SolveHolding(moved, true);
        if (!r.solved) {
            values = put;
            r = SolveHolding(moved, false);
        }
        if (!r.solved)
            values = before;
        return r;
    }

    ConstraintAnalysis Placements::Analyze() {
        system.instances = fixed.size();
        system.Build(values);
        return AnalyzeConstraints(system, UnknownsNow(), system.size, false);
    }

    namespace {

        // per column of the motions, each instance's origin velocity and angular velocity: the real change of a
        // quaternion is its scaled change over the size, its angular velocity twice the vector of dq times q's conjugate
        Eigen::MatrixXd TwistsOf(const Eigen::MatrixXd &motions, const std::vector<double> &values, double size) {
            const Eigen::Index n = (Eigen::Index)(values.size() / poseSize);
            Eigen::MatrixXd w(6 * n, motions.cols());
            for (Eigen::Index c = 0; c < motions.cols(); ++c)
                for (Eigen::Index i = 0; i < n; ++i) {
                    const Pose p = Pose::At(values, (size_t)i * poseSize);
                    const Eigen::Index u = i * (Eigen::Index)poseSize;
                    const double dw = motions(u + 3, c) / size;
                    const Vector3 dv = Vector3{motions(u + 4, c), motions(u + 5, c), motions(u + 6, c)} / size;
                    const Vector3 omega = (dv * p.w - p.v * dw - Cross(dv, p.v)) * 2.0;
                    const double row[6] = {motions(u, c), motions(u + 1, c), motions(u + 2, c), omega.x, omega.y, omega.z};
                    for (Eigen::Index k = 0; k < 6; ++k)
                        w(6 * i + k, c) = row[k];
                }
            return w;
        }

        // a motion's instances that move, it scaled so its first one moves at unit speed, each a slide, a turn about
        // the axis nearest its origin, or both
        std::vector<InstanceMotion> Described(Eigen::VectorXd w, const std::vector<double> &values, double size) {
            const auto velocity = [&](Eigen::Index i) { return Vector3{w(6 * i), w(6 * i + 1), w(6 * i + 2)}; };
            const auto rotation = [&](Eigen::Index i) { return Vector3{w(6 * i + 3), w(6 * i + 4), w(6 * i + 5)}; };
            const auto moves = [&](Eigen::Index i, double still) { return Norm(rotation(i)) * size > still || Norm(velocity(i)) > still; };
            const Eigen::Index n = w.size() / 6;
            for (Eigen::Index i = 0; i < n; ++i)
                if (moves(i, 1e-9 * w.norm())) {
                    w /= Norm(rotation(i)) * size > 1e-9 * w.norm() ? Norm(rotation(i)) : Norm(velocity(i));
                    break;
                }
            const double still = 1e-9 * w.norm();
            std::vector<InstanceMotion> out;
            for (Eigen::Index i = 0; i < n; ++i) {
                if (!moves(i, still))
                    continue;
                InstanceMotion m{(size_t)i};
                const Vector3 v = velocity(i), omega = rotation(i);
                if (Norm(omega) * size <= still) {
                    m.slide = v;
                    out.push_back(m);
                    continue;
                }
                const double turned = Dot(omega, omega), pitch = Dot(omega, v) / turned;
                m.turn = Axis{Pose::At(values, (size_t)i * poseSize).t + Cross(omega, v) / turned, omega};
                if (std::abs(pitch) * Norm(omega) > still)
                    m.slide = omega * pitch;
                out.push_back(m);
            }
            return out;
        }

    }

    // the free motions as slides first (the motions that turn nothing), then turns with what they share with a slide
    // taken off; each instance's in the order of the instances
    std::vector<std::vector<InstanceMotion>> Placements::FreeMotions() {
        system.instances = fixed.size();
        system.Build(values);
        const Unknowns x = UnknownsNow();
        const Eigen::MatrixXd w = TwistsOf(MotionBasis(system, x, system.size), values, system.size);
        if (w.cols() == 0)
            return {};
        const Eigen::Index n = w.rows() / 6;
        Eigen::MatrixXd rotations(3 * n, w.cols());
        for (Eigen::Index i = 0; i < n; ++i)
            rotations.middleRows(3 * i, 3) = w.middleRows(6 * i + 3, 3);
        const Eigen::MatrixXd still = Kernel(rotations, 1e-9), slides = w * still;
        const Eigen::MatrixXd turns = still.cols() == 0 ? w : w * Kernel(still.transpose(), 1e-9);
        std::vector<std::pair<size_t, std::vector<InstanceMotion>>> out;
        for (Eigen::Index c = 0; c < slides.cols(); ++c)
            out.push_back({0, Described(slides.col(c), values, system.size)});
        for (Eigen::Index c = 0; c < turns.cols(); ++c) {
            Eigen::VectorXd t = turns.col(c);
            if (slides.cols() > 0)
                t -= slides * slides.colPivHouseholderQr().solve(t);
            out.push_back({1, Described(t, values, system.size)});
        }
        std::stable_sort(out.begin(), out.end(), [](const auto &a, const auto &b) {
            const size_t ia = a.second.empty() ? 0 : a.second[0].instance, ib = b.second.empty() ? 0 : b.second[0].instance;
            return ia != ib ? ia < ib : a.first < b.first;
        });
        std::vector<std::vector<InstanceMotion>> motions;
        for (auto &[kind, m] : out)
            if (!m.empty())
                motions.push_back(std::move(m));
        return motions;
    }

    // all set values together, in at least steps steps: a step is halved without a solution, when its prediction moves
    // the parts more than a quarter of the size, when they move more than twice as far as predicted, or when an
    // instance turns more than 30 degrees; a smallest step that turns one more than 90 degrees is taken and named in
    // turnedRound; without a solution everything is as before
    bool Placements::WalkTo(const std::vector<std::pair<size_t, double>> &change, size_t steps, std::vector<std::string> &turnedRound) {
        constexpr double finest = 1.0 / 4096.0;
        const double smooth = std::cos(std::numbers::pi / 12.0), round = std::cos(std::numbers::pi / 4.0);
        std::vector<double> from;
        for (const auto &[k, v] : change)
            from.push_back(system.constraints[k].value);
        const std::vector<double> origin = values;
        double t = 0.0, h = 1.0 / (double)std::max<size_t>(steps, 1);
        while (t < 1.0) {
            const double next = std::min(1.0, t + h);
            for (size_t k = 0; k < change.size(); ++k)
                system.constraints[change[k].first].value = next == 1.0 ? change[k].second : from[k] + (change[k].second - from[k]) * next;
            const std::vector<double> before = values;
            const SolveResult r = SolveKeepingPlaced(true, &origin);
            const Unknowns x = UnknownsNow();
            double moved = 0.0, turned = 1.0;
            for (size_t u = 0; u < values.size(); ++u)
                moved = std::max(moved, std::abs(values[u] - before[u]) / x.scale[u]);
            for (size_t i = 0; i < fixed.size(); ++i)
                turned = std::min(turned, PoseOf(i).HalfTurnCosine(Pose::At(before, i * poseSize)));
            const bool steady = r.predicted <= 0.25 * system.size && moved <= 2.0 * r.predicted + Tol(system.size) && turned >= smooth;
            if (r.solved && (steady || h <= finest)) {
                if (turned < round)
                    turnedRound.push_back("an instance turned round in one smallest step: the assembly left the solution it stood in");
                t = next;
                h = std::min(2.0 * h, 1.0);
                continue;
            }
            values = before;
            h /= 2.0;
            if (h < finest)
                break;
        }
        if (t == 1.0) {
            placed.clear();
            return true;
        }
        values = origin;
        for (size_t k = 0; k < change.size(); ++k)
            system.constraints[change[k].first].value = from[k];
        return false;
    }

}
