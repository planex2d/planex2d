// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/facereader.hpp"
#include "planex/brep/readbody.hpp"
#include "planex/core/config.hpp"
#include "planex/core/timer.hpp"

namespace planex2d {

    namespace {

        double &Of(Vertex &w, size_t direction) { return direction == 0 ? w.x : w.y; }
        double Of(const Vertex &w, size_t direction) { return direction == 0 ? w.x : w.y; }

        // the seam of one face lies where the unrolled coordinate `across` is `place`, whole turns apart; it runs along the other
        class SeamMaker {
            private:
                // where a loop passes the seam: at a corner, the start of the loop's use; isUp: towards the growing coordinate
                struct Crossing {
                    size_t loop = 0, use = 0;
                    uint32_t vertex = 0;
                    double at = 0.0;
                    bool isUp = false;
                };

                ReadBody &body;
                uint32_t face;
                FaceReader reader;
                std::string name;
                size_t across = 0;
                double place = 0.0, turn = 0.0;
                // on a torus cut open along a first seam: where that lies
                std::optional<double> first;
                std::vector<std::vector<std::vector<Vertex>>> walks;

                std::vector<std::vector<ReadUse>> &Loops() { return body.faces[face].loops; }
                void Walk();
                bool IsWound(size_t loop, size_t direction) const;
                double AreaOf(size_t loop) const;
                bool IsOnSeam(const Vertex &w) const;
                double CellOf(const std::vector<Vertex> &course, size_t k) const;
                bool IsPlaceFree() const;
                std::vector<double> Places() const;
                void SplitEdges();
                void SplitEdge(uint32_t edge, std::vector<double> shares);
                std::vector<Crossing> Crossings() const;
                uint32_t AddSeam(uint32_t from, double low, uint32_t to, double high);
                uint32_t VertexAtPole(const FaceReader::Pole &pole);
                bool RunsOut(const std::vector<Crossing> &crossings) const;
                void Turn();
                void Join(std::vector<Crossing> crossings);
                void AddWhole();
                bool FindPlace(size_t direction);
                bool Cut();
                bool CutTwice();

            public:
                SeamMaker(ReadBody &body, uint32_t face, const std::string &call)
                    : body(body), face(face), reader(body, body.faces[face], call + ": face " + std::to_string(face)), name(call + ": face " + std::to_string(face)) {}
                // whether its outlines ran with the face on their right and were turned
                bool Make();
        };

        void SeamMaker::Walk() {
            walks.clear();
            for (const std::vector<ReadUse> &loop : Loops())
                walks.push_back(reader.Walked(loop));
        }

        bool SeamMaker::IsWound(size_t loop, size_t direction) const {
            const double turn = reader.Turns()[direction];
            const std::vector<std::vector<Vertex>> &walk = walks[loop];
            if (turn == 0.0 || walk.empty() || std::ranges::any_of(walk, &std::vector<Vertex>::empty))
                return false;
            // the walk starts at a corner that is no pole; an outline that passes a pole closes there
            double gone = 0.0;
            for (size_t k = 0; k < walk.size(); ++k) {
                gone += Of(walk[k].back(), direction) - Of(walk[k].front(), direction);
                const std::vector<Vertex> &next = walk[(k + 1) % walk.size()];
                if (reader.PoleAt(body.vertices[body.faces[face].loops[loop][(k + 1) % walk.size()].corner].point))
                    gone += Of(next.front(), direction) - Of(walk[k].back(), direction);
            }
            return std::abs(gone) > 0.5 * turn;
        }

        // positive where the loop turns left in the unrolled surface
        double SeamMaker::AreaOf(size_t loop) const {
            double area = 0.0;
            std::vector<Vertex> all;
            for (const std::vector<Vertex> &w : walks[loop])
                all.insert(all.end(), w.begin(), w.end());
            for (size_t k = 0; k < all.size(); ++k)
                area += 0.5 * Cross(all[k], all[(k + 1) % all.size()]);
            return area;
        }

        // within the file's tube, measured on the surface
        bool SeamMaker::IsOnSeam(const Vertex &w) const {
            const double off = Of(w, across) - place, least = off - turn * std::round(off / turn);
            Vertex moved = w;
            Of(moved, across) -= least;
            return Norm(ToXYZ(reader.Map(), reader.Rolled(moved)) - ToXYZ(reader.Map(), reader.Rolled(w))) <= fileTube && std::abs(least) < 0.25 * turn;
        }

        // the turn the point lies in; an end on the seam lies in its neighbour's
        double SeamMaker::CellOf(const std::vector<Vertex> &course, size_t k) const {
            const size_t last = course.size() - 1;
            const Vertex &w = course[(k == 0 || k == last) && IsOnSeam(course[k]) ? (k == 0 ? 1 : last - 1) : k];
            return std::floor((Of(w, across) - place) / turn);
        }

        // no edge lies along the seam, none only touches it
        bool SeamMaker::IsPlaceFree() const {
            for (size_t l = 0; l < walks.size(); ++l)
                for (size_t k = 0; k < walks[l].size(); ++k) {
                    const std::vector<Vertex> &w = walks[l][k];
                    if (w.empty())
                        continue;
                    if (std::ranges::count_if(w, [&](const Vertex &p) { return IsOnSeam(p); }) > 2)
                        return false;
                    const std::vector<Vertex> &before = walks[l][(k + walks[l].size() - 1) % walks[l].size()];
                    if (before.empty() || !IsOnSeam(w.front()))
                        continue;
                    const double shift = std::round((Of(before.back(), across) - Of(w.front(), across)) / turn);
                    if (CellOf(before, before.size() - 1) - shift == CellOf(w, 0))
                        return false;
                }
            return true;
        }

        // the corners first; a B-spline surface's seam is its own border
        std::vector<double> SeamMaker::Places() const {
            if (const BSplineMap *m = std::get_if<BSplineMap>(&reader.Map()))
                return {across == 0 ? m->uScale * m->uKnots[m->uDegree] : m->vScale * m->vKnots[m->vDegree]};
            std::vector<double> out;
            for (const bool isWound : {true, false})
                for (size_t l = 0; l < walks.size(); ++l)
                    if (IsWound(l, across) == isWound)
                        for (const std::vector<Vertex> &w : walks[l])
                            if (!w.empty())
                                out.push_back(Of(w.front(), across));
            const double start = out.empty() ? 0.0 : out.front();
            if (out.empty())
                out.push_back(start);
            for (int k = 0; k < 12; ++k)
                out.push_back(start + turn * (k + 0.37) / 12.0);
            return out;
        }

        // the edge's pieces take its place in every loop that uses it
        void SeamMaker::SplitEdge(uint32_t edge, std::vector<double> shares) {
            std::sort(shares.begin(), shares.end());
            const ReadEdge whole = body.edges[edge];
            std::vector<uint32_t> pieces{edge}, corners{whole.start};
            for (const double share : shares) {
                corners.push_back((uint32_t)body.vertices.size());
                body.vertices.push_back({body.PointOn(edge, share), whole.tolerance, nullptr});
                pieces.push_back((uint32_t)body.edges.size());
                body.edges.push_back(whole);
            }
            corners.push_back(whole.end);
            shares.insert(shares.begin(), 0.0);
            shares.push_back(1.0);
            for (size_t k = 0; k < pieces.size(); ++k) {
                ReadEdge &e = body.edges[pieces[k]];
                const double length = whole.curve.last - whole.curve.first;
                e.start = corners[k];
                e.end = corners[k + 1];
                e.curve.first = whole.curve.first + length * shares[k];
                e.curve.last = k + 2 == shares.size() ? whole.curve.last : whole.curve.first + length * shares[k + 1];
            }
            for (ReadFace &f : body.faces)
                for (std::vector<ReadUse> &loop : f.loops) {
                    std::vector<ReadUse> out;
                    for (const ReadUse &u : loop) {
                        if (u.edge != edge) {
                            out.push_back(u);
                            continue;
                        }
                        for (size_t k = 0; k < pieces.size(); ++k) {
                            const size_t at = u.isReversed ? pieces.size() - 1 - k : k;
                            out.push_back({pieces[at], corners[u.isReversed ? at + 1 : at], u.isReversed, std::nullopt});
                        }
                    }
                    loop = std::move(out);
                }
        }

        // where an edge's course passes the seam inside it: halved between two of its points until the share does not move
        void SeamMaker::SplitEdges() {
            std::map<uint32_t, std::vector<double>> shares;
            std::set<uint32_t> isAsked;
            for (size_t l = 0; l < walks.size(); ++l)
                for (size_t k = 0; k < walks[l].size(); ++k) {
                    const std::vector<Vertex> &w = walks[l][k];
                    const ReadUse &u = Loops()[l][k];
                    // a seam put in before is in two outlines, or twice in one
                    if (!isAsked.insert(u.edge).second)
                        continue;
                    const double steps = (double)w.size() - 1.0;
                    for (size_t i = 0; i + 1 < w.size(); ++i) {
                        const double here = CellOf(w, i), next = CellOf(w, i + 1);
                        if (here == next)
                            continue;
                        const double seam = place + turn * std::max(here, next);
                        const auto shareAt = [&](double s) { return u.isReversed ? 1.0 - s : s; };
                        double lo = (double)i / steps, hi = (double)(i + 1) / steps;
                        for (int n = 0; n < 60; ++n) {
                            const double middle = 0.5 * (lo + hi);
                            const bool isPast = (Of(reader.Unrolled(body.PointOn(u.edge, shareAt(middle)), w[i]), across) < seam) == (next > here);
                            (isPast ? lo : hi) = middle;
                        }
                        shares[u.edge].push_back(shareAt(0.5 * (lo + hi)));
                    }
                }
            for (const auto &[edge, at] : shares)
                SplitEdge(edge, at);
            if (!shares.empty())
                Walk();
        }

        std::vector<SeamMaker::Crossing> SeamMaker::Crossings() const {
            std::vector<Crossing> out;
            const double period = reader.Turns()[1 - across], from0 = first.value_or(0.0);
            const bool isUpwards = (across == 0) != reader.IsFlipped();
            for (size_t l = 0; l < walks.size(); ++l)
                for (size_t k = 0; k < walks[l].size(); ++k) {
                    const std::vector<Vertex> &w = walks[l][k], &before = walks[l][(k + walks[l].size() - 1) % walks[l].size()];
                    if (w.empty() || before.empty() || !IsOnSeam(w.front()))
                        continue;
                    const double shift = std::round((Of(before.back(), across) - Of(w.front(), across)) / turn), from = CellOf(before, before.size() - 1) - shift, to = CellOf(w, 0);
                    if (from == to)
                        continue;
                    double at = Of(w.front(), 1 - across);
                    if (period > 0.0)
                        at -= period * std::floor((at - from0) / period);
                    // the first seam is both sides of the surface cut open along it: the outline that goes on downwards from it is the upper
                    Vertex onFirst = w.front();
                    Of(onFirst, 1 - across) += from0 + period * std::round((at - from0) / period) - at;
                    if (first && Norm(ToXYZ(reader.Map(), reader.Rolled(onFirst)) - ToXYZ(reader.Map(), reader.Rolled(w.front()))) <= fileTube)
                        at = (to > from) == isUpwards ? from0 : from0 + period;
                    out.push_back({l, k, body.faces[face].loops[l][k].corner, at, to > from});
                }
            std::sort(out.begin(), out.end(), [](const Crossing &a, const Crossing &b) { return a.at < b.at; });
            return out;
        }

        // exact on every kind: a ruling, a meridian, a tube's circle, a circle about the axis, a B-spline surface's own border
        uint32_t SeamMaker::AddSeam(uint32_t from, double low, uint32_t to, double high) {
            ReadEdge e;
            e.start = from;
            e.end = to;
            e.tolerance = fileTube;
            if (const SphereMap *m = std::get_if<SphereMap>(&reader.Map())) {
                const Vector3 out = m->frame.InPlaneDirection(place / m->radius);
                e.curve.kind = ReadCurve::Kind::Circle;
                e.curve.frame = {m->frame.Origin(), Cross(out, m->frame.Normal()), out, m->frame.Normal()};
                e.curve.radius = m->radius;
                e.curve.first = low / m->radius;
                e.curve.last = high / m->radius;
            } else if (const TorusMap *m = std::get_if<TorusMap>(&reader.Map())) {
                e.curve.kind = ReadCurve::Kind::Circle;
                if (across == 0) {
                    const Vector3 out = m->frame.InPlaneDirection(place / (m->majorRadius + m->minorRadius));
                    e.curve.frame = {m->frame.Origin() + out * m->majorRadius, Cross(out, m->frame.Normal()), out, m->frame.Normal()};
                    e.curve.radius = m->minorRadius;
                    e.curve.first = low / m->minorRadius;
                    e.curve.last = high / m->minorRadius;
                } else {
                    const double tilt = place / m->minorRadius, scale = m->majorRadius + m->minorRadius;
                    e.curve.frame = {m->frame.Origin() + m->frame.Normal() * (m->minorRadius * std::sin(tilt)), m->frame.Normal(), m->frame.XDirection(), m->frame.YDirection()};
                    e.curve.radius = m->majorRadius + m->minorRadius * std::cos(tilt);
                    e.curve.first = low / scale;
                    e.curve.last = high / scale;
                }
            } else if (const BSplineMap *m = std::get_if<BSplineMap>(&reader.Map())) {
                const size_t n = m->UCount(), k = m->VCount();
                e.curve.kind = ReadCurve::Kind::BSpline;
                e.curve.spline.degree = across == 0 ? m->vDegree : m->uDegree;
                e.curve.spline.knots = across == 0 ? m->vKnots : m->uKnots;
                for (size_t i = 0; i < (across == 0 ? k : n); ++i) {
                    const size_t at = across == 0 ? i : i * k;
                    e.curve.spline.poles.push_back(m->poles[at]);
                    if (!m->weights.empty())
                        e.curve.spline.weights.push_back(m->weights[at]);
                }
                e.curve.first = low / (across == 0 ? m->vScale : m->uScale);
                e.curve.last = high / (across == 0 ? m->vScale : m->uScale);
            }
            body.edges.push_back(std::move(e));
            return (uint32_t)body.edges.size() - 1;
        }

        uint32_t SeamMaker::VertexAtPole(const FaceReader::Pole &pole) {
            for (const std::vector<ReadUse> &loop : Loops())
                for (const ReadUse &u : loop)
                    if (Norm(body.vertices[u.corner].point - pole.point) <= fileTube)
                        return u.corner;
            body.vertices.push_back({pole.point, fileTube, nullptr});
            return (uint32_t)body.vertices.size() - 1;
        }

        // an outline leaves the surface on a side where it has no end: it runs the wrong way for its face
        bool SeamMaker::RunsOut(const std::vector<Crossing> &crossings) const {
            const bool isUpwards = (across == 0) != reader.IsFlipped();
            const std::vector<FaceReader::Pole> poles = reader.Poles();
            const auto hasEnd = [&](bool isHigh) { return std::ranges::any_of(poles, [&](const FaceReader::Pole &p) { return p.along == across && p.isHigh == isHigh; }); };
            return !crossings.empty() && reader.Turns()[1 - across] == 0.0 && ((crossings.back().isUp == isUpwards && !hasEnd(true)) || (crossings.front().isUp != isUpwards && !hasEnd(false)));
        }

        void SeamMaker::Turn() {
            for (std::vector<ReadUse> &loop : Loops()) {
                std::reverse(loop.begin(), loop.end());
                for (ReadUse &u : loop) {
                    u.isReversed = !u.isReversed;
                    u.corner = u.isReversed ? body.edges[u.edge].end : body.edges[u.edge].start;
                }
            }
            Walk();
        }

        // the outlines cut open at their crossings and joined along the seam, the face on their left: a loop that crosses the seam
        // upwards reaches the strip's far side and goes on along it towards the surface's upper end, one that crosses it
        // downwards along the near side towards the lower; to the next crossing, or over the pole and back on the other side
        void SeamMaker::Join(std::vector<Crossing> crossings) {
            const size_t n = crossings.size();
            const double period = reader.Turns()[1 - across];
            const bool isUpwards = (across == 0) != reader.IsFlipped();
            std::map<size_t, uint32_t> seams;
            const auto refuse = [&](const std::string &why) { throw std::invalid_argument(name + ": " + why); };
            // from the crossing to the one above it, to the first of the next turn where the seam is closed
            const auto seamAbove = [&](size_t k) {
                if (!seams.contains(k)) {
                    const bool isLast = k + 1 == n;
                    seams[k] = AddSeam(crossings[k].vertex, crossings[k].at, crossings[isLast ? 0 : k + 1].vertex, isLast ? crossings[0].at + period : crossings[k + 1].at);
                }
                return seams[k];
            };
            std::vector<std::vector<ReadUse>> out;
            for (size_t l = 0; l < Loops().size(); ++l)
                if (std::ranges::none_of(crossings, [&](const Crossing &c) { return c.loop == l; }))
                    out.push_back(Loops()[l]);
            // the crossing after c on its loop
            const auto endOf = [&](const Crossing &c) {
                const size_t m = Loops()[c.loop].size();
                size_t best = n, least = m + 1;
                for (size_t k = 0; k < n; ++k)
                    if (crossings[k].loop == c.loop)
                        if (const size_t steps = (crossings[k].use + m - c.use - 1) % m + 1; steps < least) {
                            least = steps;
                            best = k;
                        }
                return std::pair{best, least};
            };
            std::vector<bool> isTaken(n, false);
            for (size_t start = 0; start < n; ++start) {
                if (isTaken[start])
                    continue;
                std::vector<ReadUse> loop;
                for (size_t k = start; !isTaken[k];) {
                    isTaken[k] = true;
                    const auto [end, steps] = endOf(crossings[k]);
                    for (size_t i = 0; i < steps; ++i)
                        loop.push_back(Loops()[crossings[k].loop][(crossings[k].use + i) % Loops()[crossings[k].loop].size()]);
                    const bool isTowardsHigh = crossings[end].isUp == isUpwards, isAtEnd = isTowardsHigh ? end + 1 == n : end == 0;
                    if (!isAtEnd || period > 0.0) {
                        const size_t next = isTowardsHigh ? (end + 1) % n : (end + n - 1) % n;
                        loop.push_back({seamAbove(isTowardsHigh ? end : next), crossings[end].vertex, !isTowardsHigh, std::nullopt});
                        if (crossings[next].isUp == crossings[end].isUp)
                            refuse("two of its loops run round the surface the same way");
                        k = next;
                        continue;
                    }
                    const std::vector<FaceReader::Pole> poles = reader.Poles();
                    const auto pole = std::ranges::find_if(poles, [&](const FaceReader::Pole &p) { return p.along == across && p.isHigh == isTowardsHigh; });
                    if (pole == poles.end())
                        refuse("its outline runs once round a surface that has no end on that side");
                    const uint32_t v = VertexAtPole(*pole);
                    const uint32_t seam = isTowardsHigh ? AddSeam(crossings[end].vertex, crossings[end].at, v, pole->at) : AddSeam(v, pole->at, crossings[end].vertex, crossings[end].at);
                    loop.push_back({seam, crossings[end].vertex, !isTowardsHigh, std::nullopt});
                    loop.push_back({seam, v, isTowardsHigh, std::nullopt});
                    k = end;
                }
                out.push_back(std::move(loop));
            }
            Loops() = std::move(out);
        }

        // a loop of the seam alone, from pole to pole
        void SeamMaker::AddWhole() {
            const std::vector<FaceReader::Pole> poles = reader.Poles();
            if (poles.size() != 2)
                throw std::invalid_argument(name + " has no outline and its surface is not closed");
            const uint32_t low = VertexAtPole(poles[0]), high = VertexAtPole(poles[1]), seam = AddSeam(low, poles[0].at, high, poles[1].at);
            Loops().push_back({{seam, low, false, std::nullopt}, {seam, high, true, std::nullopt}});
        }

        bool SeamMaker::FindPlace(size_t direction) {
            across = direction;
            turn = reader.Turns()[direction];
            for (const double at : Places()) {
                place = at;
                if (IsPlaceFree())
                    return true;
            }
            return false;
        }

        // along the seam at its place; whether the outlines had to be turned
        bool SeamMaker::Cut() {
            SplitEdges();
            std::vector<Crossing> crossings = Crossings();
            const bool isTurned = RunsOut(crossings);
            if (isTurned) {
                Turn();
                crossings = Crossings();
            }
            Join(std::move(crossings));
            return isTurned;
        }

        // a torus with holes only, or none: open along a tube's circle that none touches, whose two sides then run round the tube, and
        // so along a circle about the axis as any band
        bool SeamMaker::CutTwice() {
            const bool isFreeRound = FindPlace(1);
            const double round = place;
            if (!isFreeRound || !FindPlace(0))
                throw std::invalid_argument(name + ": no place for a seam: every circle touches its outline or runs along it");
            SplitEdges();
            if (std::vector<Crossing> crossings = Crossings(); !crossings.empty())
                Join(std::move(crossings));
            else {
                body.vertices.push_back({ToXYZ(reader.Map(), reader.Rolled({place, round})), fileTube, nullptr});
                const uint32_t v = (uint32_t)body.vertices.size() - 1, seam = AddSeam(v, round, v, round + reader.Turns()[1]);
                Loops().push_back({{seam, v, false, std::nullopt}});
                Loops().push_back({{seam, v, true, std::nullopt}});
            }
            first = place;
            Walk();
            across = 1;
            turn = reader.Turns()[1];
            place = round;
            return Cut();
        }

        bool SeamMaker::Make() {
            std::erase_if(Loops(), [&](const std::vector<ReadUse> &loop) { return std::ranges::all_of(loop, [&](const ReadUse &u) { return body.edges[u.edge].isPole; }); });
            Walk();
            const std::array<double, 2> turns = reader.Turns();
            if (turns[0] == 0.0 && turns[1] == 0.0)
                return false;
            std::array<bool, 2> isWound{false, false};
            bool hasOutline = false;
            for (size_t l = 0; l < walks.size(); ++l) {
                for (size_t d = 0; d < 2; ++d)
                    isWound[d] = isWound[d] || IsWound(l, d);
                hasOutline = hasOutline || (AreaOf(l) > 0.0) != reader.IsFlipped();
            }
            if (isWound[0] && isWound[1])
                throw std::invalid_argument(name + ": its loops run round the surface both ways, not read yet");
            const bool isWhole = !isWound[0] && !isWound[1];
            if (isWhole && hasOutline)
                return false;
            if (std::holds_alternative<OffsetMap>(reader.Map()))
                throw std::invalid_argument(name + ": the offset of a closed B-spline surface without a seam edge is not read yet");
            if (isWhole && turns[0] > 0.0 && turns[1] > 0.0)
                return CutTwice();
            if (!FindPlace(isWound[1] || turns[0] == 0.0 ? 1 : 0))
                throw std::invalid_argument(name + ": no place for a seam: every meridian touches its outline or runs along it");
            if (!isWhole)
                return Cut();
            SplitEdges();
            if (std::vector<Crossing> crossings = Crossings(); !crossings.empty())
                Join(std::move(crossings));
            else
                AddWhole();
            return false;
        }

    }

    ReadBody WithSeams(ReadBody body, const std::string &call) {
        static Timer timing("planex brep read seams");
        Region timed(timing);
        size_t count = 0;
        for (uint32_t f = 0; f < (uint32_t)body.faces.size(); ++f)
            if (!body.faces[f].HasPictures())
                count += SeamMaker(body, f, call).Make();
        if (count > 0)
            Warning() << call << ": the outlines of " << count << (count == 1 ? " face run" : " faces run") << " the wrong way round for the side the file says it faces; turned";
        return body;
    }

}
