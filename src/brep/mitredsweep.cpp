// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/mitredsweep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <variant>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/skin.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/curves/parametricfit.hpp"
#include "planex/curves/spline.hpp"

namespace planex2d {

    namespace {

        // the picture of the last of the points, each the copy next to the one before
        Vertex Walked(const SurfaceMap &map, Vertex from, const std::vector<Vector3> &through) {
            for (const Vector3 &p : through)
                from = NearestCopy(map, p, from);
            return from;
        }

    }

    MitredSweep::MitredSweep(const WireList &loops, const AxisSystem &profile, const Wire &spine, bool isSolid, const std::string &call)
        : loops(loops), plane(spine.Axes()), profile(profile), call(call), isSolid(isSolid), builder(call) {
        for (const Edge &e : spine.Edges()) {
            Piece p{e, {StartOf(e), EndOf(e)}, {}, std::nullopt};
            std::visit([&](const auto &c) {
                p.tangent = {c.TangentAtFraction(0.0), c.TangentAtFraction(1.0)};
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Arc>) {
                    p.center = c.Center();
                    p.isCcw = c.CCW();
                    p.sweep = c.Sweep();
                }
            }, e);
            pieces.push_back(std::move(p));
        }
        corners.resize(pieces.size() + 1);
        for (size_t k = 1; k < pieces.size(); ++k) {
            const Vertex &before = pieces[k - 1].tangent[1], &after = pieces[k].tangent[0];
            if (Dot(before, after) > 0.0 && std::abs(Cross(before, after)) <= curveAngular)
                continue;
            if (1.0 + Dot(before, after) <= curveAngular)
                throw std::invalid_argument(call + "(spine): the spine folds back on itself at corner " + std::to_string(k) + "; give a spine that turns less than a half turn");
            corners[k].emplace(pieces[k].at[0], MitreCorner::Rail{before, pieces[k - 1].center}, MitreCorner::Rail{after, pieces[k].center});
        }
        for (const Wire &loop : loops)
            SplitProfile(loop);
    }

    void MitredSweep::SplitProfile(const Wire &wire) {
        const size_t first = points.size();
        const Vertex left = LeftOf(pieces[0].tangent[0]);
        const Vector3 start = plane.ToXYZ(pieces[0].at[0]), across = plane.XDirection() * left.x + plane.YDirection() * left.y;
        const auto cornerOf = [&](const Vertex &p) {
            const Vector3 off = profile.ToXYZ(p) - start;
            return Corner{Dot(off, across), Dot(off, plane.Normal())};
        };
        double size = 0.0;
        for (const Edge &e : wire.Edges())
            size = std::max(size, Norm(profile.ToXYZ(StartOf(e)) - start) + Norm(start));
        const double rounding = ssi::PointRounding(size);
        const auto add = [&](Corner c, bool isOnSpine) {
            if (isOnSpine || std::abs(c.offset) <= rounding)
                c.offset = 0.0;
            points.push_back(c);
        };
        add(cornerOf(StartOf(wire.Edges().front())), false);
        size_t edges = sides.empty() ? 0 : sides.back().of + 1;
        for (const Edge &e : wire.Edges()) {
            const Curve<double, Vertex> c = PlaneCurveOf(e);
            Curve<double, Vector3> seen;
            seen.degree = c.degree;
            seen.knots = c.knots;
            seen.weights = c.weights;
            for (const Vertex &p : c.poles) {
                const Corner q = cornerOf(p);
                seen.poles.push_back({q.offset, q.height, 0.0});
            }
            std::vector<double> cuts;
            // a crossing on a knot may be found from both of its spans or, a rounding past each one's end, from neither
            std::vector<double> crossings = Skin::PlaneCrossings(seen, {}, {1.0, 0.0, 0.0});
            for (size_t i = seen.degree + 1; i < seen.poles.size(); ++i)
                if (std::abs(seen.At(seen.knots[i]).x) <= rounding)
                    crossings.push_back(seen.knots[i]);
            for (const double t : crossings)
                if (Norm(c.At(t) - StartOf(e)) > rounding && Norm(c.At(t) - EndOf(e)) > rounding)
                    cuts.push_back(t);
            std::sort(cuts.begin(), cuts.end());
            cuts.erase(std::unique(cuts.begin(), cuts.end(), [&](double a, double b) { return Norm(c.At(a) - c.At(b)) <= rounding; }), cuts.end());
            const size_t onSpine = cuts.size();
            if (cuts.empty() && StartOf(e) == EndOf(e))
                cuts.push_back(0.5 * (c.First() + c.Last()));
            cuts.push_back(c.Last());
            double t = c.First();
            Vertex from = StartOf(e);
            for (size_t k = 0; k < cuts.size(); ++k) {
                const bool isLast = k + 1 == cuts.size();
                const Vertex to = isLast ? EndOf(e) : c.At(cuts[k]);
                Edge piece = std::visit([&](const auto &x) -> Edge {
                    using E = std::decay_t<decltype(x)>;
                    if constexpr (std::is_same_v<E, Line>)
                        return Line(from, to);
                    else if constexpr (std::is_same_v<E, Spline>)
                        return cuts.size() == 1 ? x : Spline::FromCurve(c.Segment(t, cuts[k])).front();
                    else
                        return Arc(from, to, x.Center(), x.CCW());
                }, e);
                SetProps(piece, PropsOf(e));
                const double middle = seen.At(0.5 * (t + cuts[k])).x;
                add(cornerOf(to), k < onSpine);
                sides.push_back({std::move(piece), points.size() - 2, points.size() - 1, std::abs(middle) <= rounding ? 0.0 : middle, e, edges});
                from = to;
                t = cuts[k];
            }
            ++edges;
        }
        if (wire.IsClosed()) {
            points.pop_back();
            sides.back().to = first;
        }
    }

    std::vector<MitredSweep::Stretch> MitredSweep::StretchesOf(const Side &s) const {
        std::vector<Stretch> out;
        const size_t n = pieces.size();
        for (size_t k = 0; k < n; ++k) {
            const bool isArc = pieces[k].center.has_value();
            const auto endAt = [&](size_t joint, int after) -> Place {
                if (!corners[joint])
                    return {Kind::Station, joint, joint == 0 ? 1 : 0};
                if (corners[joint]->IsInner(s.offset) && corners[joint]->HasArc())
                    return {Kind::Rails, joint};
                return isArc && s.offset != 0.0 ? Place{Kind::Station, joint, after} : Place{Kind::Bisector, joint};
            };
            const Place from = endAt(k, 1), to = endAt(k + 1, 0);
            if (corners[k] && from.kind == Kind::Station)
                out.push_back({k, -1, {Kind::Bisector, k}, from});
            out.push_back({k, 0, from, to});
            if (corners[k + 1] && to.kind == Kind::Station)
                out.push_back({k, 1, to, {Kind::Bisector, k + 1}});
        }
        return out;
    }

    Vertex MitredSweep::FlatAt(const Place &p, double offset) const {
        if (p.kind == Kind::Bisector)
            return corners[p.joint]->OnBisector(offset).p;
        if (p.kind == Kind::Rails) {
            const std::optional<MitreCorner::Meet> m = corners[p.joint]->OnRails(offset);
            if (!m)
                throw std::invalid_argument(call + "(profile): the profile reaches farther to the inner side of corner " + std::to_string(p.joint) +
                                            " than the arc beside it allows; give a smaller profile or a larger arc");
            return m->p;
        }
        const Piece &x = p.after ? pieces[p.joint] : pieces[p.joint - 1];
        const size_t end = p.after ? 0 : 1;
        return x.at[end] + LeftOf(x.tangent[end]) * offset;
    }

    uint32_t MitredSweep::VertexOf(size_t point, const Place &p) {
        const Place at = points[point].offset == 0.0 && corners[p.joint] ? Place{Kind::Bisector, p.joint} : p;
        const auto [found, isNew] = vertices.try_emplace({point, at}, 0u);
        if (isNew)
            found->second = builder.AddVertex(PointAt(at, points[point]));
        return found->second;
    }

    AxisSystem MitredSweep::StandingAt(const Place &p) const {
        const auto spaced = [&](const Vertex &t) { return plane.XDirection() * t.x + plane.YDirection() * t.y; };
        const Piece &x = p.after ? pieces[p.joint] : pieces[p.joint - 1];
        const size_t end = p.after ? 0 : 1;
        const Vector3 t0 = spaced(pieces[0].tangent[0]), l0 = spaced(LeftOf(pieces[0].tangent[0])), t1 = spaced(x.tangent[end]), l1 = spaced(LeftOf(x.tangent[end]));
        const auto turned = [&](const Vector3 &v) { return t1 * Dot(v, t0) + l1 * Dot(v, l0) + plane.Normal() * Dot(v, plane.Normal()); };
        return AxisSystem(plane.ToXYZ(x.at[end]) + turned(profile.Origin() - plane.ToXYZ(pieces[0].at[0])), turned(profile.Normal()), turned(profile.XDirection()));
    }

    // the surface the side makes along the piece, straight stretches made longer at both ends by what a corner can add
    SurfaceMap MitredSweep::MapOf(const Side &s, const Stretch &x) const {
        const Piece &piece = pieces[x.piece];
        const bool isStart = x.beyond <= 0;
        AxisSystem standing = StandingAt(isStart ? Place{Kind::Station, x.piece, 1} : Place{Kind::Station, x.piece + 1, 0});
        Wire path(plane);
        if (piece.center && x.beyond == 0)
            path.Add(piece.edge);
        else {
            double reach = 0.0;
            for (const Corner &c : points)
                reach = std::max(reach, std::abs(c.offset));
            const Vertex t = piece.tangent[isStart ? 0 : 1];
            const double length = x.beyond == 0 ? Norm(piece.at[1] - piece.at[0]) : 0.0;
            double more = length + reach;
            for (const size_t j : {x.piece, x.piece + 1})
                if (corners[j])
                    more = std::max(more, length + 2.0 * Norm(corners[j]->OnBisector(reach).p - corners[j]->OnBisector(0.0).p));
            standing.Translate((plane.XDirection() * t.x + plane.YDirection() * t.y) * -more);
            const Vertex from = piece.at[isStart ? 0 : 1] - t * more;
            path.Add(Line(from, from + t * (length + 2.0 * more)));
        }
        Wire one(standing);
        one.Add(s.whole);
        return SweptSurface(one, path, {}, call).Faces()[0].Map();
    }

    // a station's edge and a straight upright edge are lines of the surface; on a plane the bisector's cut is the profile edge's
    // affine image; the others fitted through exact points, tangents and curvatures
    Edge MitredSweep::CrossPicture(const SurfaceMap &map, const Side &s, const Place &p, const Vertex &a, const Vertex &b) const {
        if (p.kind == Kind::Station || (std::holds_alternative<Line>(s.edge) && points[s.from].offset == points[s.to].offset))
            return Line(a, b);
        const Vertex left = LeftOf(pieces[0].tangent[0]);
        const Vector3 across = plane.XDirection() * left.x + plane.YDirection() * left.y, start = plane.ToXYZ(pieces[0].at[0]);
        const auto spaced = [&](const Vertex &v) { return plane.XDirection() * v.x + plane.YDirection() * v.y; };
        const auto along = [&](const Vertex &v, const Vector3 &d) { return Dot(profile.XDirection() * v.x + profile.YDirection() * v.y, d); };
        const Curve<double, Vertex> c = PlaneCurveOf(s.edge);
        const PlaneMap *flat = std::get_if<PlaneMap>(&map);
        if (flat && p.kind == Kind::Bisector) {
            if (std::holds_alternative<Line>(s.edge))
                return Line(a, b);
            Curve<double, Vertex> q = c;
            for (Vertex &x : q.poles) {
                const Vector3 off = profile.ToXYZ(x) - start;
                x = flat->ToUV(PointAt(p, {Dot(off, across), Dot(off, plane.Normal())}));
            }
            q.poles.front() = a;
            q.poles.back() = b;
            return Spline::FromCurve(q).front();
        }
        const auto jets = [&](double t) {
            const Vector3 off = profile.ToXYZ(c.At(t)) - start;
            const Vertex d1 = c.At(t, 1), d2 = c.At(t, 2);
            const double offset = Dot(off, across), x1 = along(d1, across), x2 = along(d2, across), y1 = along(d1, plane.Normal()), y2 = along(d2, plane.Normal());
            const std::optional<MitreCorner::Meet> m = p.kind == Kind::Bisector ? corners[p.joint]->OnBisector(offset) : corners[p.joint]->OnRails(offset);
            if (!m)
                throw std::invalid_argument(call + "(profile): the profile reaches farther to the inner side of corner " + std::to_string(p.joint) +
                                            " than the arc beside it allows; give a smaller profile or a larger arc");
            const Vector3 at = plane.ToXYZ(m->p) + plane.Normal() * Dot(off, plane.Normal());
            const Vector3 v1 = spaced(m->d) * x1 + plane.Normal() * y1, v2 = spaced(m->dd) * (x1 * x1) + spaced(m->d) * x2 + plane.Normal() * y2;
            const double share = (t - c.First()) / (c.Last() - c.First());
            const Vertex uv = NearestCopy(map, at, a * (1.0 - share) + b * share);
            const SurfacePartials f = Partials(map, uv);
            const double e = Dot(f.u, f.u), g = Dot(f.u, f.v), h = Dot(f.v, f.v), det = e * h - g * g;
            const auto solved = [&](const Vector3 &r) { return Vertex{(Dot(r, f.u) * h - Dot(r, f.v) * g) / det, (e * Dot(r, f.v) - g * Dot(r, f.u)) / det}; };
            const Vertex w = solved(v1);
            return CurveJet{uv, w, solved(v2 - f.uu * (w.x * w.x) - f.uv * (2.0 * w.x * w.y) - f.vv * (w.y * w.y))};
        };
        Curve<double, Vertex> q = ParametricFit(jets, c.First(), c.Last(), call);
        q.poles.front() = a;
        q.poles.back() = b;
        return Spline::FromCurve(q).front();
    }

    // round an arc a circle on a plane and on a cone's sector, else a line of the surface; next: a point of the rail past a
    Edge MitredSweep::RailPicture(const SurfaceMap &map, const Stretch &x, const Vertex &a, const Vertex &b, const Vector3 &next) const {
        const PlaneMap *flat = std::get_if<PlaneMap>(&map);
        if (!pieces[x.piece].center || x.beyond != 0 || (!flat && !std::holds_alternative<ConeMap>(map)))
            return Line(a, b);
        const Vertex center = flat ? flat->ToUV(plane.ToXYZ(*pieces[x.piece].center)) : Vertex{};
        return Arc(a, b, center, Cross(a - center, NearestCopy(map, next, a) - center) > 0.0);
    }

    void MitredSweep::AddSide(size_t side) {
        const Side &s = sides[side];
        const Curve<double, Vertex> c = PlaneCurveOf(s.edge);
        const Vertex left = LeftOf(pieces[0].tangent[0]);
        const Vector3 across = plane.XDirection() * left.x + plane.YDirection() * left.y, start = plane.ToXYZ(pieces[0].at[0]);
        const auto cornerAt = [&](double share) {
            const Vector3 off = profile.ToXYZ(c.At(c.First() + (c.Last() - c.First()) * share)) - start;
            return Corner{Dot(off, across), Dot(off, plane.Normal())};
        };
        constexpr int samples = 8;
        for (const Stretch &x : StretchesOf(s)) {
            const Piece &piece = pieces[x.piece];
            const SurfaceMap map = MapOf(s, x);
            const auto railOf = [&](size_t point) {
                const Vertex p = FlatAt(x.from, points[point].offset), q = FlatAt(x.to, points[point].offset);
                std::vector<Vector3> out;
                const auto refuse = [&] {
                    throw std::invalid_argument(call + "(spine): piece " + std::to_string(x.piece + 1) + " of the spine is shorter than the mitre at its end takes from it; "
                                                "give a longer piece or a smaller profile");
                };
                if (piece.center && x.beyond == 0) {
                    const Vertex a = p - *piece.center, b = q - *piece.center;
                    const double sense = piece.isCcw ? 1.0 : -1.0;
                    double turn = std::atan2(sense * Cross(a, b), Dot(a, b));
                    if (turn <= 0.0)
                        turn += 2.0 * std::numbers::pi;
                    if (turn > 0.5 * piece.sweep + std::numbers::pi)
                        refuse();
                    for (int k = 1; k <= samples; ++k) {
                        const double angle = sense * turn * k / samples;
                        out.push_back(plane.ToXYZ(k == samples ? q : *piece.center + Rotated(a, Vertex{}, std::cos(angle), std::sin(angle))) + plane.Normal() * points[point].height);
                    }
                    return out;
                }
                if (x.beyond == 0 && !(Dot(q - p, piece.tangent[0]) > 0.0))
                    refuse();
                out.push_back(plane.ToXYZ(q) + plane.Normal() * points[point].height);
                return out;
            };
            const auto crossing = [&](const Place &p) {
                std::vector<Vector3> out;
                for (int k = 1; k < samples; ++k)
                    out.push_back(PointAt(p, cornerAt((double)k / samples)));
                out.push_back(PointAt(p, points[s.to]));
                return out;
            };
            const std::array<std::vector<Vector3>, 2> along{railOf(s.from), railOf(s.to)};
            const Vertex a = ToUV(map, PointAt(x.from, points[s.from])), b = Walked(map, a, crossing(x.from)), d = Walked(map, a, along[0]), e = Walked(map, b, along[1]);
            const std::array<uint32_t, 4> v{VertexOf(s.from, x.from), VertexOf(s.to, x.from), VertexOf(s.from, x.to), VertexOf(s.to, x.to)};
            const auto cross = [&](const Place &p, uint32_t from, uint32_t to) {
                const auto [found, isNew] = crossEdges.try_emplace({side, p}, 0u);
                if (isNew)
                    found->second = builder.AddEdge(from, to, faces);
                return found->second;
            };
            std::vector<Shape3dBuilder::Picture> pictures{{CrossPicture(map, s, x.from, a, b), cross(x.from, v[0], v[1]), v[0], v[1], {}},
                                                          {CrossPicture(map, s, x.to, d, e), cross(x.to, v[2], v[3]), v[2], v[3], {}}};
            const auto rail = [&](size_t point, uint32_t from, uint32_t to, const Vertex &p, const Vertex &q, const Vector3 &beside) {
                if (from == to)
                    return;
                const auto [found, isNew] = rails.try_emplace({point, x.piece, (size_t)(x.beyond + 1)}, 0u);
                if (isNew)
                    found->second = builder.AddEdge(from, to, faces);
                pictures.push_back({RailPicture(map, x, p, q, beside), found->second, from, to, {}});
            };
            rail(s.from, v[0], v[2], a, d, along[0].front());
            rail(s.to, v[1], v[3], b, e, along[1].front());
            // outward: the profile's direction (its loop counterclockwise about the spine) times the spine's there
            const Corner middle = cornerAt(0.5);
            const Vertex slope = c.At(0.5 * (c.First() + c.Last()), 1);
            const Vector3 along3 = profile.XDirection() * slope.x + profile.YDirection() * slope.y;
            const Vertex at = FlatAt(x.from, middle.offset);
            Vertex t = piece.tangent[x.beyond > 0 ? 1 : 0];
            if (piece.center && x.beyond == 0)
                t = LeftOf(at - *piece.center) * (piece.isCcw ? 1.0 : -1.0);
            const auto spaced = [&](const Vertex &w) { return plane.XDirection() * w.x + plane.YDirection() * w.y; };
            const Vector3 outward = Cross(spaced(LeftOf(t)) * (Dot(along3, across) / Norm(t)) + plane.Normal() * Dot(along3, plane.Normal()), spaced(t)) * turnSense;
            const Vector3 normal = Normal(map, ToUV(map, PointAt(x.from, middle)));
            builder.AddFace(map, std::move(pictures), PropsOf(s.edge));
            // a level edge's faces lie in one plane, beyond an arc's end as well
            const bool isLevel = std::holds_alternative<Line>(s.edge) && std::abs(points[s.from].height - points[s.to].height) <= ssi::PointRounding(points[s.from].height);
            parts[{s.of, x.piece, isLevel ? 1 : (size_t)(x.beyond + 1)}].push_back(faces);
            shell.faces.push_back({faces++, Dot(normal, outward) < 0.0});
        }
    }

    void MitredSweep::AddCap(bool isEnd) {
        const Place p = isEnd ? Place{Kind::Station, pieces.size(), 0} : Place{Kind::Station, 0, 1};
        const PlaneMap map{StandingAt(p)};
        const Vertex t = isEnd ? pieces.back().tangent[1] : pieces.front().tangent[0];
        const Vector3 outward = (plane.XDirection() * t.x + plane.YDirection() * t.y) * (isEnd ? 1.0 : -1.0);
        std::vector<Shape3dBuilder::Picture> pictures;
        for (size_t k = 0; k < sides.size(); ++k)
            pictures.push_back({sides[k].edge, crossEdges.at({k, p}), VertexOf(sides[k].from, p), VertexOf(sides[k].to, p), {}});
        builder.AddFace(map, std::move(pictures));
        shell.faces.push_back({faces++, Dot(map.frame.Normal(), outward) < 0.0});
    }

    Shape3d MitredSweep::Made(const Properties &props) && {
        double area = 0.0;
        for (const Side &s : sides)
            area += ExactSignedArea(s.edge, Vertex{});
        // the profile's plane's (h, v) against (offset, height) about the spine
        const Vertex left = LeftOf(pieces[0].tangent[0]);
        const Vector3 across = plane.XDirection() * left.x + plane.YDirection() * left.y;
        const double sense = Dot(profile.XDirection(), across) * Dot(profile.YDirection(), plane.Normal()) - Dot(profile.YDirection(), across) * Dot(profile.XDirection(), plane.Normal());
        turnSense = area * sense < 0.0 ? -1.0 : 1.0;
        for (size_t k = 0; k < sides.size(); ++k)
            AddSide(k);
        if (isSolid) {
            AddCap(false);
            AddCap(true);
        }
        const uint32_t made = builder.AddShell(std::move(shell));
        if (isSolid) {
            Solid3d solid{{{made, false}}};
            solid.props = props;
            builder.AddSolid(std::move(solid));
        }
        std::vector<std::vector<uint32_t>> groups;
        for (const auto &[key, group] : parts)
            if (group.size() > 1)
                groups.push_back(group);
        const Shape3d out = builder.Build();
        return groups.empty() ? out : FacesMerged(out, groups);
    }

}
