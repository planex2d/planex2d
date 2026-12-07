// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "planex/curves/blend.hpp"
#include "planex/wire/corner.hpp"
#include "planex/wire/chain.hpp"

namespace planex2d {

    inline std::string SizeText(double x) { return NumberText(x, 6); }

    inline void CheckLength(const std::string &call, const char *what, double x) {
        if (!(x > 0.0) || !std::isfinite(x))
            throw std::invalid_argument(call + ": " + what + " must be a positive, finite length, not " + SizeText(x) +
                                        "; give a length greater than 0");
    }

    // x to six significant digits: down, so that it still fits where x does, or to the nearest
    inline double DownRounded(double x) {
        const double unit = std::pow(10.0, std::floor(std::log10(x)) - 5.0);
        return std::floor(x / unit) * unit;
    }
    inline double NearRounded(double x) {
        const double unit = std::pow(10.0, std::floor(std::log10(x)) - 5.0);
        return std::round(x / unit) * unit;
    }

    struct FilletRule {
        static constexpr const char *kind = "Fillet";
        static constexpr bool reverse = false;
        double r;

        void Check(const std::string &call) const { CheckLength(call, "r", r); }
        double Size() const { return r; }
        std::string Text(double size) const { return "radius " + SizeText(size); }
        std::optional<CornerCut> Cutting(const Arm &a, const Arm &b, double size) const { return RoundingOf(a, b, size); }
        Edge Joining(const Arm &, const Arm &, const CornerCut &made) const { return made.Joining(); }
    };

    struct CurvatureFilletRule : FilletRule {
        Edge Joining(const Arm &first, const Arm &second, const CornerCut &made) const {
            const Curve<double, Vertex> c = G2Blend<double, Vertex>(made.first, first.TangentAt(made.first) * -1.0, -first.CurvatureAt(made.first),
                                                                    made.second, second.TangentAt(made.second), second.CurvatureAt(made.second));
            return Spline::FromCurve(c).front();
        }
    };

    // d on the first edge, d2 on the second, angle in degrees to the first
    struct ChamferRule {
        static constexpr const char *kind = "Chamfer";
        double d;
        std::optional<double> d2, angle;
        bool reverse = false;

        void Check(const std::string &call) const {
            CheckLength(call, "d", d);
            if (d2)
                CheckLength(call, "d2", *d2);
            if (d2 && angle)
                throw std::invalid_argument(call + ": d2 and angle both give the second side of the chamfer; give one of them");
            if (angle && !(*angle > 0.0 && *angle < 180.0))
                throw std::invalid_argument(call + ": angle must be between 0 and 180 degrees, not " + SizeText(*angle) +
                                            "; give the angle to the first edge");
        }
        double Size() const { return d; }
        std::string Text(double size) const {
            return "d " + SizeText(size) + (d2 ? ", d2 " + SizeText(*d2 * size / d) : std::string());
        }
        std::optional<CornerCut> Cutting(const Arm &a, const Arm &b, double size) const {
            return ChamferingOf(a, b, size, d2.value_or(d) * size / d, angle);
        }
        Edge Joining(const Arm &, const Arm &, const CornerCut &made) const { return made.Joining(); }
    };

    struct CornerRun {
        std::vector<char> forward;
    };

    inline Properties MergedWithoutPartition(const Properties &first, const Properties &second) {
        return WithoutPartition(MergedProperties(first, second));
    }

    inline Properties CornerProperties(const Arm &first, const Arm &second, const std::string &id) {
        const Properties merged = MergedWithoutPartition(PropsOf(first.edge), PropsOf(second.edge));
        return ChangedProperties(merged, [&](ShapeProperties &q) { q.id = id; });
    }

    std::string OffVertex(const Vertex &p, const std::vector<Vertex> &vertices, const std::string &select);

    // a problem as text, empty for none
    inline std::string CornerEndsProblem(const std::string &where, size_t ends) {
        if (ends == 0)
            return where + " is on no vertex";
        if (ends != 2)
            return where + " has " + std::to_string(ends) + " edge end" + (ends > 1 ? "s" : "") + ", a corner needs exactly two";
        return {};
    }

    template <class Rule>
    std::string CornerCutOf(const std::string &where, const Arm &first, const Arm &second, const Rule &rule, CornerCut &cut) {
        if (first.IsTangentTo(second))
            return where + ": the edges meet tangentially or fold back onto each other, there is no corner to cut";
        const std::optional<CornerCut> found = rule.Cutting(first, second, rule.Size());
        if (!found) {
            auto fits = [&](double size) { return rule.Cutting(first, second, size).has_value(); };
            const double largest = LargestFit(fits, rule.Size());
            const double shown = fits(NearRounded(largest)) ? NearRounded(largest) : DownRounded(largest);
            return where + ": " + rule.Text(rule.Size()) + " does not fit" +
                   (largest > 0.0 ? ", the largest that fits is " + rule.Text(shown) : ", the edges leave no room for one");
        }
        cut = *found;
        return {};
    }

    void ReportCorners(const std::string &call, size_t done, const std::vector<std::string> &failed, const std::vector<std::string> &pairs);

    // a corner as its call plans it: the keys of its two edges (a wire's indices, a sketch's elements), its arms in the
    // rule's order and where it cuts them
    struct PlannedCorner {
        Vertex at;
        std::array<size_t, 2> edges;
        std::array<Arm, 2> arms;
        CornerCut cut;

        Vertex CutOn(size_t k) const { return k == 0 ? cut.first : cut.second; }
    };

    // two cuts on one edge from its two ends pass each other; cuts that meet exactly are viable
    inline bool Overlap(const Arm &arm, const Vertex &cut, const Vertex &other) {
        return arm.Along(cut) > arm.Along(other) && !cut.IsClose(other, arm.Tolerance());
    }

    // the corners of one call whose cuts overlap on an edge they share: each such pair left as it is, whatever the order,
    // with the largest size both fit; marks the corners left
    template <class Rule>
    std::vector<char> OverlappingPairs(const std::vector<std::optional<PlannedCorner>> &plans, const Rule &rule, std::vector<std::string> &pairs) {
        std::vector<char> left(plans.size(), 0);
        for (size_t k = 0; k < plans.size(); ++k)
            for (size_t l = k + 1; l < plans.size(); ++l)
                for (size_t m = 0; m < 2 && plans[k] && plans[l]; ++m)
                    for (size_t n = 0; n < 2; ++n) {
                        const PlannedCorner &a = *plans[k], &b = *plans[l];
                        if (a.edges[m] != b.edges[n] || !Overlap(a.arms[m], a.CutOn(m), b.CutOn(n)))
                            continue;
                        auto fits = [&](double size) {
                            const std::optional<CornerCut> ca = rule.Cutting(a.arms[0], a.arms[1], size), cb = rule.Cutting(b.arms[0], b.arms[1], size);
                            return ca && cb && !Overlap(a.arms[m], m == 0 ? ca->first : ca->second, n == 0 ? cb->first : cb->second);
                        };
                        const double largest = LargestFit(fits, rule.Size());
                        const double shown = fits(NearRounded(largest)) ? NearRounded(largest) : DownRounded(largest);
                        pairs.push_back("the corners at " + PointText(a.at) + " and " + PointText(b.at) + ": " + rule.Text(rule.Size()) +
                                        " does not fit at both on the edge between them" +
                                        (largest > 0.0 ? ", the largest both fit is " + rule.Text(shown) : std::string()));
                        left[k] = left[l] = 1;
                    }
        return left;
    }

    // a problem as text, empty for none; plan set only for a corner that can be cut
    template <class Rule>
    std::string PlanCorner(const Wire &w, const Vertex &p, const Rule &rule, const CornerRun &run, std::optional<PlannedCorner> &plan) {
        const std::string where = "the corner at " + PointText(p);
        const std::vector<size_t> ends = w.EndpointsAt(p);
        if (ends.empty())
            return OffVertex(p, w.Endpoints(), "select it with vertices(near=...)");
        if (std::string why = CornerEndsProblem(where, ends.size()); !why.empty())
            return why;
        size_t i = ends[0] / 2, j = ends[1] / 2;
        if (i == j)
            return where + " is where one edge closes on itself";
        if (w.Owner(i) != w.Owner(j))
            return where + " joins edges of different parts";
        Arm first{w[i], ends[0] % 2 == 1}, second{w[j], ends[1] % 2 == 1};
        if (((bool)run.forward[i] == first.atEnd) == rule.reverse) {
            std::swap(first, second);
            std::swap(i, j);
        }
        CornerCut cut;
        if (std::string why = CornerCutOf(where, first, second, rule, cut); !why.empty())
            return why;
        plan = PlannedCorner{p, {i, j}, {first, second}, cut};
        return {};
    }

    template <class Rule>
    std::string CutCorner(Wire &w, const Vertex &p, const Rule &rule, CornerRun &run, const std::string &id) {
        std::optional<PlannedCorner> plan;
        if (std::string why = PlanCorner(w, p, rule, run, plan); !why.empty())
            return why;
        const size_t i = plan->edges[0], j = plan->edges[1];
        const Arm &first = plan->arms[0], &second = plan->arms[1];
        const CornerCut &cut = plan->cut;
        const bool usedFirst = first.IsUsedUpBy(cut.first), usedSecond = second.IsUsedUpBy(cut.second);
        CornerCut made = cut;
        made.first = usedFirst ? first.Far() : first.Shortened(cut.first).Corner();
        made.second = usedSecond ? second.Far() : second.Shortened(cut.second).Corner();
        Edge added = rule.Joining(first, second, made);
        SetProps(added, CornerProperties(first, second, id));
        const uint32_t owner = w.Owner(i);
        if (!usedFirst)
            w[i] = first.Shortened(cut.first).edge;
        if (!usedSecond)
            w[j] = second.Shortened(cut.second).edge;
        const size_t at = std::max(i, j) == std::min(i, j) + 1 ? std::max(i, j) : w.Size();
        w.Insert(at, std::move(added), owner);
        run.forward.insert(run.forward.begin() + (long)at, 1);
        std::vector<bool> used(w.Size(), false);
        used[i < at ? i : i + 1] = usedFirst;
        used[j < at ? j : j + 1] = usedSecond;
        w.Erase(used);
        Erase(run.forward, used);
        return {};
    }

    template <class Rule>
    void Wire::CutCorners(const std::vector<Vertex> &at, const Rule &rule, const std::string &call) {
        rule.Check(call);
        Wire cut = *this;
        cut.AssignIds();
        std::vector<Vertex> corners;
        for (const Vertex &p : at)
            if (std::none_of(corners.begin(), corners.end(), [&](const Vertex &q) { return q.IsClose(p, Tol()); }))
                corners.push_back(p);
        const std::string scope = std::string(Rule::kind) + "." + std::to_string(cut.LastNumber(std::string(Rule::kind) + ".") + 1);
        CornerRun run{cut.Traversal()};
        std::vector<std::optional<PlannedCorner>> plans(corners.size());
        for (size_t k = 0; k < corners.size(); ++k)
            PlanCorner(cut, corners[k], rule, run, plans[k]);
        std::vector<std::string> failed, pairs;
        const std::vector<char> left = OverlappingPairs(plans, rule, pairs);
        size_t done = 0;
        for (size_t k = 0; k < corners.size(); ++k) {
            if (left[k])
                continue;
            const std::string id = corners.size() == 1 ? scope : scope + "." + std::to_string(k + 1);
            if (std::string why = CutCorner(cut, corners[k], rule, run, id); why.empty())
                ++done;
            else
                failed.push_back(std::move(why));
        }
        ReportCorners(call, done, failed, pairs);
        *this = std::move(cut);
    }

}
