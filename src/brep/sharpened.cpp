// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/sharpened.hpp"

#include <algorithm>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>

#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    std::optional<Edge> ReEnded(const Edge &picture, const Vertex &from, const Vertex &to) {
        return std::visit([&](const auto &e) -> std::optional<Edge> {
            using E = std::decay_t<decltype(e)>;
            if constexpr (std::is_same_v<E, Line>)
                return Line(from, to);
            else if constexpr (std::is_same_v<E, Arc>)
                return Arc(from, to, e.Center(), e.CCW());
            else if constexpr (std::is_same_v<E, Circle>)
                return Circle(e.Center(), from, e.CCW());
            else
                return std::nullopt;
        }, picture);
    }

    Topology TopologyOf(const Shape3d &s) {
        Topology t;
        for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
            t.ends.push_back({s.Edges()[k].start, s.Edges()[k].end});
            t.faces.push_back(s.Edges()[k].faces);
            t.names.push_back(s.EdgeText(k));
        }
        for (const Vertex3d &v : s.Vertices())
            t.points.push_back(v.point);
        return t;
    }

    void Sharpened(const Topology &t, const std::vector<bool> &isSharp, MovedFaces &m, const CornerEnds &ends, const std::string &call) {
        const auto isOn = [](const SurfaceMap &map, const Vector3 &p) { return Norm(p - ToXYZ(map, ToUV(map, p))) <= ssi::PointRounding(Norm(p)); };
        const auto pictureOf = [&](uint32_t face, uint32_t edge) -> const Shape3dBuilder::Picture & {
            for (const Shape3dBuilder::Picture &p : m.pictures[face])
                if (p.link == edge)
                    return p;
            throw std::logic_error(call + ": edge " + std::to_string(edge) + " has no picture on face " + std::to_string(face));
        };
        std::vector<std::vector<uint32_t>> edgesAt(t.points.size());
        for (uint32_t k = 0; k < (uint32_t)t.ends.size(); ++k) {
            edgesAt[t.ends[k][0]].push_back(k);
            if (t.ends[k][1] != t.ends[k][0])
                edgesAt[t.ends[k][1]].push_back(k);
        }
        const std::vector<Vector3> before = m.points;
        std::vector<bool> isCorner(t.points.size(), false), isSet(t.points.size(), false);
        for (const auto &[key, at] : ends)
            isCorner[key[0]] = true;
        for (uint32_t v = 0; v < (uint32_t)t.points.size(); ++v) {
            if (isCorner[v] || std::none_of(edgesAt[v].begin(), edgesAt[v].end(), [&](uint32_t k) { return isSharp[k]; }))
                continue;
            std::vector<uint32_t> faces;
            for (uint32_t k : edgesAt[v])
                for (uint32_t f : t.faces[k])
                    if (std::find(faces.begin(), faces.end(), f) == faces.end())
                        faces.push_back(f);
            std::optional<Vector3> at;
            for (uint32_t k : edgesAt[v]) {
                if (isSharp[k] || at)
                    continue;
                const uint32_t face = t.faces[k].front();
                const Shape3dBuilder::Picture &p = pictureOf(face, k);
                const std::vector<uint32_t>::const_iterator other = std::find_if(faces.begin(), faces.end(), [&](uint32_t f) {
                    return std::find(t.faces[k].begin(), t.faces[k].end(), f) == t.faces[k].end();
                });
                if (!std::holds_alternative<Line>(p.edge) || other == faces.end())
                    continue;
                const SurfaceMap &map = m.maps[face];
                const Vector3 a = ToXYZ(map, StartOf(p.edge)), b = ToXYZ(map, EndOf(p.edge));
                // a straight line in space: the plane through it across the face holds it
                if (!(Norm(a - b) > 0.0) || !isOn(PlaneMap{AxisSystem(a, Cross(b - a, Normal(map, StartOf(p.edge))), b - a)}, ToXYZ(map, std::visit([](const auto &x) { return x.PointAtFraction(0.5); }, p.edge))))
                    continue;
                at = ssi::MeetingPointNear(map, PlaneMap{AxisSystem(a, Cross(b - a, Normal(map, StartOf(p.edge))), b - a)}, m.maps[*other], m.points[v]);
            }
            if (!at && faces.size() >= 3)
                at = ssi::MeetingPointNear(m.maps[faces[0]], m.maps[faces[1]], m.maps[faces[2]], t.points[v]);
            if (!at || std::any_of(faces.begin(), faces.end(), [&](uint32_t f) { return !isOn(m.maps[f], *at); }))
                throw std::invalid_argument(call + ": the moved faces at vertex " + std::to_string(v) + " meet in no one point: not built yet");
            m.points[v] = *at;
            isSet[v] = true;
        }
        for (uint32_t f = 0; f < (uint32_t)m.pictures.size(); ++f)
            for (Shape3dBuilder::Picture &p : m.pictures[f]) {
                const auto cornerEnd = [&](uint32_t v) -> std::optional<Vector3> {
                    if (const CornerEnds::const_iterator e = p.link ? ends.find({v, f, *p.link}) : ends.end(); e != ends.end())
                        return e->second;
                    return std::nullopt;
                };
                const SurfaceMap &map = m.maps[f];
                // an end the vertex pass set takes that point even where the face's move put it already
                const auto endAt = [&](uint32_t v, const Vertex &own) {
                    const std::optional<Vector3> at = cornerEnd(v);
                    return at ? *at : isSet[v] ? m.points[v] : ToXYZ(map, own);
                };
                // a set point left where it was is only the owner's picture's end
                const auto isOff = [&](uint32_t v) { return cornerEnd(v) || m.points[v] != before[v] || (isSet[v] && m.owners[v] != f); };
                const bool isMoved = isOff(p.from) || isOff(p.to);
                if (!isMoved && !(p.link && isSharp[*p.link]))
                    continue;
                const Vector3 from = endAt(p.from, StartOf(p.edge)), to = endAt(p.to, EndOf(p.edge));
                const Vector3 was = ToXYZ(map, EndOf(p.edge)) - ToXYZ(map, StartOf(p.edge));
                const Vertex a = NearestCopy(map, from, StartOf(p.edge)), b = NearestCopy(map, to, EndOf(p.edge));
                std::optional<Edge> picture = ReEnded(p.edge, a, b);
                if (p.link && isSharp[*p.link]) {
                    const std::vector<uint32_t> &on = t.faces[*p.link];
                    const SurfaceMap &other = m.maps[on[0] == f ? on[1] : on[0]];
                    const auto middle = [&](const Edge &c) { return ToXYZ(map, std::visit([](const auto &x) { return x.PointAtFraction(0.5); }, c)); };
                    if (!picture || !isOn(other, middle(*picture)))
                        picture = ssi::CutPicture(map, map, other, map, p.edge, from, to, NearestCopy(map, from * 0.875 + to * 0.125, a), ssi::fitTolerance);
                    if (!picture)
                        throw std::invalid_argument(call + ": the moved faces at edge " + t.names[*p.link] + " give no cut between its moved vertices");
                } else if (!picture)
                    throw std::invalid_argument(call + ": a moved vertex leaves the end of edge " + (p.link ? t.names[*p.link] : std::string("0")) + "'s curve: not built yet");
                if (p.from != p.to && Dot(to - from, was) <= 0.0)
                    throw std::invalid_argument(call + ": edge " + (p.link ? t.names[*p.link] : std::string("0")) + " turns round: a face vanishes under the offset (not built yet)");
                std::visit([&](auto &x) { x.props = PropsOf(p.edge); }, *picture);
                p.edge = *picture;
            }
    }

}
