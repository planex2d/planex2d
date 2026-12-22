// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/offset3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <map>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/sharpened.hpp"
#include "planex/brep/solid3d.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/normalslab.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/config.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/curve.hpp"
#include "planex/curves/parametricfit.hpp"
#include "planex/curves/spline.hpp"
#include "planex/shape/measure.hpp"

namespace planex2d {

    namespace {

        Edge OneSpline(const Curve<double, Vertex> &c) {
            std::vector<Spline> pieces = Spline::FromCurve(c);
            if (pieces.size() != 1)
                throw std::logic_error("Offset: a moved picture fell into " + std::to_string(pieces.size()) + " pieces");
            return pieces.front();
        }

        // a span per quarter turn or less, its middle pole weighted by the cosine of half its sweep; sweep signed, a left
        // turn positive
        Curve<double, Vertex> RationalArc(const Vertex &center, const Vertex &start, const Vertex &end, double sweep) {
            const size_t spans = std::max<size_t>(1, (size_t)std::ceil(std::abs(sweep) / (0.5 * std::numbers::pi)));
            const double half = 0.5 * sweep / (double)spans, radius = Norm(start - center);
            const double first = std::atan2(start.y - center.y, start.x - center.x);
            Curve<double, Vertex> c;
            c.degree = 2;
            c.knots = {0.0, 0.0, 0.0};
            c.poles = {start};
            c.weights = {1.0};
            for (size_t k = 0; k < spans; ++k) {
                const double middle = first + (2.0 * (double)k + 1.0) * half, next = middle + half;
                c.poles.push_back(center + Vertex{std::cos(middle), std::sin(middle)} * (radius / std::cos(half)));
                c.poles.push_back(k + 1 == spans ? end : center + Vertex{std::cos(next), std::sin(next)} * radius);
                c.weights.push_back(std::cos(half));
                c.weights.push_back(1.0);
                c.knots.insert(c.knots.end(), k + 1 == spans ? 3 : 2, (double)(k + 1));
            }
            return c;
        }

        // k: the scale across (u) and along (v)
        Edge Stretched(const Edge &picture, const Vertex &k) {
            Edge moved = picture;
            if (k.x == k.y) {
                std::visit([&](auto &e) { e.Scale(Vertex{0.0, 0.0}, k.x); }, moved);
                return moved;
            }
            const auto at = [&](const Vertex &p) { return Vertex{p.x * k.x, p.y * k.y}; };
            moved = std::visit([&](const auto &e) -> Edge {
                using E = std::decay_t<decltype(e)>;
                Curve<double, Vertex> c;
                if constexpr (std::is_same_v<E, Line>)
                    return Line(at(e.Start()), at(e.End()));
                else if constexpr (std::is_same_v<E, Arc>)
                    c = RationalArc(e.Center(), e.Start(), e.End(), e.CCW() ? e.Sweep() : -e.Sweep());
                else if constexpr (std::is_same_v<E, Circle>)
                    c = RationalArc(e.Center(), e.Origin(), e.Origin(), (e.CCW() ? 2.0 : -2.0) * std::numbers::pi);
                else
                    c = BSplineCurve(e.BSpline(), false);
                for (Vertex &p : c.poles)
                    p = at(p);
                return OneSpline(c);
            }, picture);
            std::visit([&](auto &e) { e.props = PropsOf(picture); }, moved);
            return moved;
        }

        // fitted within the bound on a cut's picture; the ends exactly the picture's own, moved
        template <class P>
        Edge Refitted(const Edge &picture, const P &at, double reach) {
            std::optional<Curve<double, Vertex>> exact;
            if (const Spline *s = std::get_if<Spline>(&picture))
                exact = BSplineCurve(s->BSpline(), false);
            const auto point = [&](double t) {
                if (t == 0.0 || t == 1.0)
                    return at(t == 0.0 ? StartOf(picture) : EndOf(picture));
                if (exact)
                    return at(exact->At(exact->First() + t * (exact->Last() - exact->First())));
                return at(std::visit([&](const auto &e) { return e.PointAtFraction(t); }, picture));
            };
            const double size = Norm(BoxOf(picture).Size()) + 3.0 * std::abs(reach);
            return OneSpline(SampledFit(point, 0.0, 1.0, "Offset", ssi::fitTolerance / size));
        }

        Edge Spread(const Edge &picture, double c) {
            const auto at = [&](const Vertex &p) {
                const double s = Norm(p);
                if (!(s > 0.0 && s + c > 0.0))
                    throw std::invalid_argument("Offset: a cone's face meets its tip or is moved past it");
                return p * ((s + c) / s);
            };
            Edge moved = std::visit([&](const auto &e) -> Edge {
                using E = std::decay_t<decltype(e)>;
                if constexpr (std::is_same_v<E, Line>) {
                    const double size = std::max(Norm(e.Start()), Norm(e.End()));
                    if (Dot(e.Start(), e.End()) > 0.0 && std::abs(Cross(e.Start(), e.End())) <= ssi::PointRounding(size) * size)
                        return Line(at(e.Start()), at(e.End()));
                } else if constexpr (std::is_same_v<E, Arc>) {
                    if (Norm(e.Center()) <= ssi::PointRounding(e.Radius()))
                        return Arc(at(e.Start()), at(e.End()), e.Center(), e.CCW());
                } else if constexpr (std::is_same_v<E, Circle>) {
                    if (Norm(e.Center()) <= ssi::PointRounding(e.Radius()))
                        return Circle(e.Center(), at(e.Origin()), e.CCW());
                }
                return Refitted(picture, at, c);
            }, picture);
            std::visit([&](auto &e) { e.props = PropsOf(picture); }, moved);
            return moved;
        }

        // the result is a picture on moved, MovedBy(map, d); a B-spline face's and an offset face's (U, V) stay, their
        // pictures scaled from map's scales to moved's
        Edge MovedPicture(const SurfaceMap &map, const SurfaceMap &moved, double d, const Edge &picture) {
            return std::visit([&](const auto &m) -> Edge {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, PlaneMap>)
                    return picture;
                else if constexpr (std::is_same_v<M, SphereMap>)
                    return Stretched(picture, Vertex{(m.radius + d) / m.radius, (m.radius + d) / m.radius});
                else if constexpr (std::is_same_v<M, CylinderMap>)
                    return Stretched(picture, Vertex{(m.radius + d) / m.radius, 1.0});
                else if constexpr (std::is_same_v<M, TorusMap>)
                    return Stretched(picture, Vertex{(m.majorRadius + m.minorRadius + d) / (m.majorRadius + m.minorRadius), (m.minorRadius + d) / m.minorRadius});
                else if constexpr (std::is_same_v<M, ConeMap>)
                    return Spread(picture, d / std::tan(m.halfAngle));
                else if constexpr (std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap>) {
                    const OffsetMap &o = std::get<OffsetMap>(moved);
                    return Stretched(picture, Vertex{o.uScale / m.uScale, o.vScale / m.vScale});
                } else if constexpr (std::is_same_v<M, NormalSweepMap>)
                    throw std::invalid_argument("a thickened surface's side face is not moved yet");
                else {
                    const double r = m.surface->Ball().Radius();
                    return Stretched(picture, Vertex{1.0, (r + (m.surface->IsAway() ? d : -d)) / r});
                }
            }, map);
        }

        // true: the face's outward normal is minus its map's (out of its solid, an open shell's face by its use)
        std::vector<bool> TurnedFaces(const Shape3d &s, const std::string &call) {
            std::vector<std::optional<bool>> isTurned(s.Faces().size());
            for (const Solid3d &solid : s.Solids())
                for (const OrientedShell &shell : solid.shells)
                    for (const OrientedFace &o : s.Shells()[shell.shell].faces)
                        if (!isTurned[o.face])
                            isTurned[o.face] = o.isReversed != shell.isReversed;
            for (const Shell3d &shell : s.Shells())
                for (const OrientedFace &o : shell.faces)
                    if (!isTurned[o.face])
                        isTurned[o.face] = o.isReversed;
            std::vector<bool> turned;
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                if (!isTurned[f])
                    throw std::invalid_argument(call + ": face " + s.FaceText(f) + " is in no shell");
                turned.push_back(*isTurned[f]);
            }
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k)
                if (const size_t n = s.Edges()[k].faces.size(); n == 0 || n > 2)
                    throw std::invalid_argument(call + ": edge " + s.EdgeText(k) + " lies on " + std::to_string(n) + " faces");
            return turned;
        }

        // 1e-6: the fillet's bound on touching surfaces (`IsTouchAt`)
        std::vector<bool> SharpEdges(const Shape3d &s, const std::vector<bool> &isTurned) {
            const auto outward = [&](uint32_t f, const Vector3 &p) {
                const SurfaceMap &map = s.Faces()[f].Map();
                return Normal(map, ToUV(map, p)) * (isTurned[f] ? -1.0 : 1.0);
            };
            std::vector<bool> isSharp;
            for (const Edge3d &e : s.Edges()) {
                bool sharp = false;
                if (e.faces.size() == 2)
                    for (double t : {0.0, 0.5, 1.0}) {
                        const Vector3 p = std::visit([&](const auto &c) { return c.PointAtFraction(t); }, e.curve);
                        const Vector3 a = outward(e.faces[0], p), b = outward(e.faces[1], p);
                        sharp = sharp || !(Norm(Cross(a, b)) <= 1e-6 && Dot(a, b) > 0.0);
                    }
                isSharp.push_back(sharp);
            }
            return isSharp;
        }

        // face f's map moved by move along its normal (by d along its outward one); a B-spline or offset face refused where
        // the move reaches a curvature radius on the face (a cusp), naming the face and d
        SurfaceMap MovedFace(const Shape3d &s, uint32_t f, double move, double d, const std::string &call) {
            const Face3d &face = s.Faces()[f];
            const auto scale = [](const auto &m) { return Vertex{m.uScale, m.vScale}; };
            std::optional<Vertex> spline;
            if (const BSplineMap *m = std::get_if<BSplineMap>(&face.Map()))
                spline = scale(*m);
            else if (const OffsetMap *m = std::get_if<OffsetMap>(&face.Map()))
                spline = scale(*m);
            if (!spline)
                return ssi::MovedBy(face.Map(), move);
            try {
                SurfaceMap moved = ssi::MovedBy(face.Map(), move);
                if (const std::optional<Vector3> at = std::get<OffsetMap>(moved).CuspIn(face.Domain().Edges(), *spline))
                    throw std::invalid_argument("it reaches the surface's curvature radius on its concave side (a cusp) at (" +
                                                NumberText(at->x) + ", " + NumberText(at->y) + ", " + NumberText(at->z) + ")");
                return moved;
            } catch (const std::invalid_argument &e) {
                throw std::invalid_argument(call + ": face " + s.FaceText(f) + " moved by " + NumberText(d) + ": " + e.what());
            }
        }

        // d: per face; a face moved by 0 keeps its map and pictures as they are
        MovedFaces Moved(const Shape3d &s, const std::vector<bool> &isTurned, const std::vector<double> &d, const std::string &call, const std::vector<bool> &isSkipped = {}) {
            MovedFaces m;
            m.pictures.resize(s.Faces().size());
            std::vector<std::optional<Vector3>> points(s.Vertices().size());
            m.owners.assign(s.Vertices().size(), (uint32_t)s.Faces().size());
            const auto nearest = [&](const Vector3 &p) {
                uint32_t best = 0;
                for (uint32_t v = 1; v < (uint32_t)s.Vertices().size(); ++v)
                    if (Norm(s.Vertices()[v].point - p) < Norm(s.Vertices()[best].point - p))
                        best = v;
                return best;
            };
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                const Face3d &face = s.Faces()[f];
                const bool isKept = d[f] == 0.0;
                const double move = isTurned[f] ? -d[f] : d[f];
                if (!isSkipped.empty() && isSkipped[f]) {
                    m.maps.push_back(face.Map());
                    continue;
                }
                m.maps.push_back(isKept ? face.Map() : MovedFace(s, f, move, d[f], call));
                for (const Edge &e : face.Domain().Edges().Edges()) {
                    const Properties &p = PropsOf(e);
                    const bool isLinked = p && p->edge3d;
                    const Edge along = isLinked && !s.RunsAlong(f, e) ? ReversedOf(e) : e;
                    const Edge moved = isKept ? along : MovedPicture(face.Map(), m.maps.back(), move, along);
                    const uint32_t from = isLinked ? s.Edges()[*p->edge3d].start : nearest(face.PointAt(StartOf(e)));
                    const uint32_t to = isLinked ? s.Edges()[*p->edge3d].end : nearest(face.PointAt(EndOf(e)));
                    for (const auto &[v, at] : {std::pair{from, StartOf(moved)}, std::pair{to, EndOf(moved)}})
                        if (!points[v]) {
                            points[v] = ToXYZ(m.maps.back(), at);
                            m.owners[v] = f;
                        }
                    m.pictures[f].push_back({moved, isLinked ? std::optional(*p->edge3d) : std::nullopt, from, to});
                }
            }
            // a vertex on no face (left by a face that went) keeps its place, unused
            for (uint32_t v = 0; v < (uint32_t)points.size(); ++v)
                m.points.push_back(points[v] ? *points[v] : s.Vertices()[v].point);
            return m;
        }

        // a face not pinned where the edge has one: a pinned face's own face is added later
        uint32_t CreatorOf(const Shape3d &s, const std::vector<uint32_t> &faces, const std::vector<bool> &isPinned = {}) {
            const auto rank = [&](uint32_t f) { return std::tuple{!isPinned.empty() && isPinned[f], CreatorRank(s.Faces()[f].Map()), f}; };
            return *std::min_element(faces.begin(), faces.end(), [&](uint32_t f, uint32_t g) { return rank(f) < rank(g); });
        }

        uint32_t CreatorOf(const Shape3d &s, const Edge3d &e) { return CreatorOf(s, e.faces); }

        std::vector<bool> GoneFaces(const Shape3d &s, const std::vector<bool> &isTurned, const std::vector<double> &d) {
            std::vector<bool> isGone(s.Faces().size(), false);
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
                isGone[f] = d[f] != 0.0 && ssi::IsGone(s.Faces()[f].Map(), isTurned[f] ? -d[f] : d[f]);
            return isGone;
        }

        // swept along the face's outward normal from -t2 to t; moved: the edge at -t2 and at t; rulings: at its ends
        struct Side {
            SurfaceMap map;
            std::vector<Edge> moved, rulings;
            bool isReversed = false;
        };

        // from: the curve's point on the first face's side; into: the moved face a lone parting edge's tube runs into
        struct Corner {
            uint32_t vertex = 0;
            std::vector<uint32_t> parting;
            uint32_t into = 0;
            Vector3 from, to;
        };

        struct Corners {
            CornerEnds ends;
            std::vector<Corner> at;
        };

        // the L-type corners where parting (isGap) and sharp edges meet; before Sharpened; radius: the parting edges' tubes'
        Corners CornersOf(const Shape3d &s, const std::vector<bool> &isGap, const std::vector<bool> &isSharp, const MovedFaces &m, double radius, const std::string &call) {
            const auto refused = [&](uint32_t v) { return std::invalid_argument(call + ": at vertex " + std::to_string(v) + " round and sharp edges meet in a corner not built yet"); };
            const auto carried = [&](uint32_t k, uint32_t face, const SurfaceMap &onto, uint32_t v, const std::optional<Vector3> &near = std::nullopt) -> Vector3 {
                for (const Shape3dBuilder::Picture &p : m.pictures[face]) {
                    if (p.link != k || !std::holds_alternative<Line>(p.edge))
                        continue;
                    const SurfaceMap &map = m.maps[face];
                    const Vector3 a = ToXYZ(map, StartOf(p.edge)), b = ToXYZ(map, EndOf(p.edge));
                    const PlaneMap across{AxisSystem(a, Cross(b - a, Normal(map, StartOf(p.edge))), b - a)};
                    const Vector3 middle = ToXYZ(map, std::get<Line>(p.edge).PointAtFraction(0.5));
                    if (Norm(middle - across.ToXYZ(across.ToUV(middle))) > ssi::PointRounding(Norm(middle)))
                        continue;
                    if (const std::optional<Vector3> x = ssi::MeetingPointNear(map, across, onto, near ? *near : p.from == v ? a : b))
                        return *x;
                }
                throw refused(v);
            };
            const auto endOn = [&](uint32_t k, uint32_t face, uint32_t v) {
                for (const Shape3dBuilder::Picture &p : m.pictures[face])
                    if (p.link == k)
                        return ToXYZ(m.maps[face], p.from == v ? StartOf(p.edge) : EndOf(p.edge));
                throw std::logic_error(call + ": edge " + std::to_string(k) + " has no picture on face " + std::to_string(face));
            };
            Corners corners;
            CornerEnds &ends = corners.ends;
            for (uint32_t v = 0; v < (uint32_t)s.Vertices().size(); ++v) {
                std::vector<uint32_t> edges, faces, gaps, sharp;
                for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k)
                    if (s.Edges()[k].start == v || s.Edges()[k].end == v) {
                        edges.push_back(k);
                        (isGap[k] ? gaps : sharp).push_back(k);
                        for (uint32_t f : s.Edges()[k].faces)
                            if (std::find(faces.begin(), faces.end(), f) == faces.end())
                                faces.push_back(f);
                    }
                if (gaps.empty() || std::none_of(sharp.begin(), sharp.end(), [&](uint32_t k) { return isSharp[k]; }))
                    continue;
                if (edges.size() != 3 || faces.size() != 3 || std::any_of(edges.begin(), edges.end(), [&](uint32_t k) { return s.Edges()[k].faces.size() != 2; }))
                    throw refused(v);
                const auto third = [&](uint32_t a, uint32_t b) {
                    for (uint32_t f : faces)
                        if (f != a && f != b)
                            return f;
                    return a;
                };
                const auto between = [&](uint32_t a, uint32_t b) {
                    for (uint32_t k : edges)
                        if ((s.Edges()[k].faces[0] == a && s.Edges()[k].faces[1] == b) || (s.Edges()[k].faces[0] == b && s.Edges()[k].faces[1] == a))
                            return k;
                    throw refused(v);
                };
                if (gaps.size() == 1) {
                    const uint32_t e = gaps[0], a = s.Edges()[e].faces[0], b = s.Edges()[e].faces[1], c = third(a, b);
                    const uint32_t ka = between(a, c), kb = between(b, c);
                    const Vector3 pa = carried(e, a, m.maps[c], v), pb = carried(e, b, m.maps[c], v);
                    ends[{v, a, e}] = ends[{v, a, ka}] = ends[{v, c, ka}] = pa;
                    ends[{v, b, e}] = ends[{v, b, kb}] = ends[{v, c, kb}] = pb;
                    corners.at.push_back({v, {e}, c, pa, pb});
                } else {
                    const uint32_t k = sharp[0], a = s.Edges()[k].faces[0], b = s.Edges()[k].faces[1], c = third(a, b);
                    const uint32_t ea = between(c, a), eb = between(c, b);
                    const Vector3 pab = carried(ea, a, m.maps[b], v), pba = carried(eb, b, m.maps[a], v), pc = endOn(ea, c, v);
                    if (Norm(endOn(eb, c, v) - pc) > ssi::PointRounding(Norm(pc)))
                        throw refused(v);
                    ends[{v, c, ea}] = ends[{v, c, eb}] = pc;
                    if (Norm(pba - pab) <= ssi::PointRounding(Norm(pab))) {
                        ends[{v, a, k}] = ends[{v, b, k}] = ends[{v, a, ea}] = ends[{v, b, eb}] = pab;
                        corners.at.push_back({v, {ea, eb}, c, pab, pc});
                        continue;
                    }
                    // uneven angles: one tube leaves its wall lower on the sharp edge; it runs up the other wall to where that
                    // one's tube starts, then the two tubes meet
                    const Vector3 at = s.Vertices()[v].point, far = s.Vertices()[s.Edges()[k].start == v ? s.Edges()[k].end : s.Edges()[k].start].point;
                    const bool isFirst = Dot(pab - pba, far - at) > 0.0;
                    const uint32_t lower = isFirst ? ea : eb, upper = isFirst ? eb : ea, lowerWall = isFirst ? a : b, upperWall = isFirst ? b : a;
                    const Vector3 start = isFirst ? pab : pba, along = s.Vertices()[s.Edges()[lower].end].point - s.Vertices()[s.Edges()[lower].start].point;
                    const Vector3 meeting = carried(upper, upperWall, CylinderMap{AxisSystem(at, along, pc - at), radius}, v, isFirst ? pba : pab);
                    ends[{v, a, k}] = ends[{v, b, k}] = ends[{v, lowerWall, lower}] = start;
                    ends[{v, upperWall, upper}] = meeting;
                    corners.at.push_back({v, {lower}, upperWall, start, meeting});
                    corners.at.push_back({v, {lower, upper}, c, meeting, pc});
                }
            }
            return corners;
        }

        struct Border {
            bool isLine = true;
            Vector3 centre, axis;
            double radius = 0.0;
        };

        // none where the face's normals along the picture sweep no plane, cylinder or cone
        std::optional<Border> BorderOf(const SurfaceMap &map, const Edge &picture) {
            const auto isSame = [](double a, double b) { return std::abs(a - b) <= ssi::PointRounding(std::max(std::abs(a), std::abs(b))); };
            const Line *line = std::get_if<Line>(&picture);
            const Arc *arc = std::get_if<Arc>(&picture);
            const Circle *circle = std::get_if<Circle>(&picture);
            const std::optional<Vertex> centre = arc ? std::optional(arc->Center()) : circle ? std::optional(circle->Center()) : std::nullopt;
            const double radius = arc ? arc->Radius() : circle ? circle->Radius() : 0.0;
            const bool isAcross = line && isSame(line->Start().x, line->End().x), isAlong = line && isSame(line->Start().y, line->End().y);
            return std::visit([&](const auto &m) -> std::optional<Border> {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, PlaneMap>) {
                    if (line)
                        return Border{};
                    if (centre)
                        return Border{false, m.ToXYZ(*centre), m.frame.Normal(), radius};
                } else if constexpr (std::is_same_v<M, CylinderMap>) {
                    if (isAcross)
                        return Border{};
                    if (isAlong)
                        return Border{false, m.frame.Origin() + m.frame.Normal() * line->Start().y, m.frame.Normal(), m.radius};
                } else if constexpr (std::is_same_v<M, ConeMap>) {
                    if (line) {
                        const double size = std::max(Norm(line->Start()), Norm(line->End()));
                        if (Dot(line->Start(), line->End()) > 0.0 && std::abs(Cross(line->Start(), line->End())) <= ssi::PointRounding(size) * size)
                            return Border{};
                    } else if (centre && Norm(*centre) <= ssi::PointRounding(radius))
                        return Border{false, m.frame.Origin() + m.frame.Normal() * (radius * std::cos(m.halfAngle)), m.frame.Normal(), radius * std::sin(m.halfAngle)};
                } else if constexpr (std::is_same_v<M, SphereMap>) {
                    if (isAcross)
                        return Border{false, m.frame.Origin(), Cross(m.frame.Normal(), m.frame.InPlaneDirection(line->Start().x / m.radius)), m.radius};
                    if (isAlong && std::cos(line->Start().y / m.radius) > 0.0)
                        return Border{false, m.frame.Origin() + m.frame.Normal() * (m.radius * std::sin(line->Start().y / m.radius)), m.frame.Normal(),
                                      m.radius * std::cos(line->Start().y / m.radius)};
                } else if constexpr (std::is_same_v<M, TorusMap>) {
                    if (isAcross) {
                        const Vector3 out = m.frame.InPlaneDirection(line->Start().x / (m.majorRadius + m.minorRadius));
                        return Border{false, m.frame.Origin() + out * m.majorRadius, Cross(m.frame.Normal(), out), m.minorRadius};
                    }
                    if (isAlong) {
                        const double tube = line->Start().y / m.minorRadius;
                        return Border{false, m.frame.Origin() + m.frame.Normal() * (m.minorRadius * std::sin(tube)), m.frame.Normal(),
                                      m.majorRadius + m.minorRadius * std::cos(tube)};
                    }
                }
                return std::nullopt;
            }, map);
        }

        // a B-spline face's border along an iso line of its own (U, V): the side on the base's normals along it, its ends
        // and w by knowing; sScale the larger of the two skins' scales along the line
        std::optional<Side> SweptSideOf(const Shape3d &s, uint32_t face, bool isTurned, const Edge &picture, double t, double t2) {
            const BSplineMap *base = std::get_if<BSplineMap>(&s.Faces()[face].Map());
            const Line *line = std::get_if<Line>(&picture);
            if (!base || !line)
                return std::nullopt;
            const Line along = s.RunsAlong(face, picture) ? *line : Line(line->End(), line->Start());
            const Vertex a = along.Start(), b = along.End();
            const bool isAlongV = a.x == b.x;
            if (!isAlongV && a.y != b.y)
                return std::nullopt;
            const double side = isTurned ? -1.0 : 1.0, own = isAlongV ? base->vScale : base->uScale;
            const auto scaleOf = [&](double d) {
                if (d == 0.0)
                    return own;
                const OffsetMap moved(*base, d);
                return isAlongV ? moved.vScale : moved.uScale;
            };
            const double sScale = std::max(scaleOf(side * t), scaleOf(-side * t2));
            const double at = isAlongV ? a.x / base->uScale : a.y / base->vScale;
            const double s0 = (isAlongV ? a.y : a.x) / own * sScale, s1 = (isAlongV ? b.y : b.x) / own * sScale;
            Side out;
            out.map = NormalSweepMap{*base, isAlongV, at, side, sScale, -t2, t};
            out.moved = {Line({s0, -t2}, {s1, -t2}), Line({s0, t}, {s1, t})};
            out.rulings = {Line({s0, -t2}, {s0, t}), Line({s1, -t2}, {s1, t})};
            return out;
        }

        // along an arc the face's outward normal n = alpha r + beta axis (r away from the centre) keeps alpha and beta: the
        // side a ring in the plane across the axis (beta 0), a cylinder about it (alpha 0), else a cone with its tip on it.
        // A cylinder's u grows counterclockwise about its frame's normal from its x, a cone's turn clockwise in its picture
        Side SideOf(const Shape3d &s, uint32_t face, bool isTurned, const Edge &picture, uint32_t edge, const std::array<Vector3, 2> &inner,
                    const std::array<Vector3, 2> &outer, double t, double t2) {
            const Face3d &f = s.Faces()[face];
            const Edge3d &e = s.Edges()[edge];
            const Vector3 start = s.Vertices()[e.start].point, end = s.Vertices()[e.end].point;
            const std::optional<Border> border = BorderOf(f.Map(), picture);
            const std::optional<Side> swept = border ? std::nullopt : SweptSideOf(s, face, isTurned, picture, t, t2);
            if (!border && !swept)
                throw std::invalid_argument("ThickSurface: edge " + s.EdgeText(edge) + " sweeps into none of the surfaces built yet");
            const Vector3 n = Normal(f.Map(), ToUV(f.Map(), start)) * (isTurned ? -1.0 : 1.0);
            Side side;
            if (swept)
                side = *swept;
            else if (border->isLine) {
                const PlaneMap map{AxisSystem(start, Cross(end - start, n), end - start)};
                side.map = map;
                side.moved = {Line(map.ToUV(inner[0]), map.ToUV(inner[1])), Line(map.ToUV(outer[0]), map.ToUV(outer[1]))};
                side.rulings = {Line(map.ToUV(inner[0]), map.ToUV(outer[0])), Line(map.ToUV(inner[1]), map.ToUV(outer[1]))};
            } else {
                const Vector3 &axis = border->axis, &centre = border->centre;
                const double rho = border->radius;
                const Vector3 radial = Normalized(start - centre - axis * Dot(start - centre, axis)), across = Cross(axis, radial);
                const auto angleOf = [&](const Vector3 &p) { return std::atan2(Dot(p - centre, across), Dot(p - centre, radial)); };
                // a quarter of the way along: within half a turn of the start, on the side it turns to
                const bool isCcw = angleOf(std::visit([](const auto &c) { return c.PointAtFraction(0.25); }, e.curve)) > 0.0;
                const double last = angleOf(end), turn = 2.0 * std::numbers::pi;
                const double sweep = e.start == e.end ? (isCcw ? turn : -turn) : isCcw ? (last > 0.0 ? last : last + turn) : (last < 0.0 ? last : last - turn);
                const double alpha = Dot(n, radial), beta = Dot(n, axis), rounding = ssi::PointRounding(0.0);
                if (std::abs(beta) <= rounding) {
                    if (!(rho - alpha * t2 > 0.0 && rho + alpha * t > 0.0))
                        throw std::invalid_argument("ThickSurface: the thickness at edge " + s.EdgeText(edge) + " reaches its circle's centre");
                    const PlaneMap map{AxisSystem(centre, axis, radial)};
                    side.map = map;
                    if (e.start == e.end)
                        side.moved = {Circle({0.0, 0.0}, map.ToUV(inner[0]), isCcw), Circle({0.0, 0.0}, map.ToUV(outer[0]), isCcw)};
                    else
                        side.moved = {Arc(map.ToUV(inner[0]), map.ToUV(inner[1]), {0.0, 0.0}, isCcw), Arc(map.ToUV(outer[0]), map.ToUV(outer[1]), {0.0, 0.0}, isCcw)};
                    side.rulings = {Line(map.ToUV(inner[0]), map.ToUV(outer[0])), Line(map.ToUV(inner[1]), map.ToUV(outer[1]))};
                } else if (std::abs(alpha) <= rounding) {
                    const bool isAhead = isCcw == (beta > 0.0);
                    const double reach = rho * std::abs(sweep), from = isAhead ? 0.0 : reach, to = isAhead ? reach : 0.0;
                    side.map = CylinderMap{AxisSystem(centre, n, (isAhead ? start : end) - centre), rho};
                    side.moved = {Line({from, -t2}, {to, -t2}), Line({from, t}, {to, t})};
                    side.rulings = {Line({from, -t2}, {from, t}), Line({to, -t2}, {to, t})};
                } else {
                    const double sign = alpha > 0.0 ? 1.0 : -1.0, low = rho / std::abs(alpha) - sign * t2, high = rho / std::abs(alpha) + sign * t;
                    if (!(low > 0.0 && high > 0.0))
                        throw std::invalid_argument("ThickSurface: the thickness at edge " + s.EdgeText(edge) + " reaches the tip of the cone its side lies on");
                    const double halfAngle = std::acos(std::min(1.0, std::abs(beta))), theta = sweep * (alpha * beta > 0.0 ? 1.0 : -1.0);
                    const auto at = [&](double r, double angle) { return Vertex{r * std::cos(angle * std::sin(halfAngle)), -r * std::sin(angle * std::sin(halfAngle))}; };
                    side.map = ConeMap{AxisSystem(centre - axis * (rho * beta / alpha), axis * (alpha * beta > 0.0 ? 1.0 : -1.0), radial), halfAngle, 0.5 * theta};
                    side.moved = {Arc(at(low, 0.0), at(low, theta), {0.0, 0.0}, theta < 0.0), Arc(at(high, 0.0), at(high, theta), {0.0, 0.0}, theta < 0.0)};
                    side.rulings = {Line(at(low, 0.0), at(high, 0.0)), Line(at(low, theta), at(high, theta))};
                }
            }
            // out of the face from a point beside the edge's middle: an imported face's loops may run either way about its
            // map's normal
            const auto at = [&](double x) { return std::visit([&](const auto &c) { return c.PointAtFraction(x); }, picture); };
            const Vertex middle = at(0.5), along = at(0.501) - at(0.499);
            const Vertex beside = middle + Vertex{-along.y, along.x} * (1e-3 * Norm(BoxOf(picture).Size()) / Norm(along));
            const Vector3 m = ToXYZ(f.Map(), middle), b = ToXYZ(f.Map(), beside);
            const Vector3 out = f.Locate(b) == Where::Inside ? m - b : b - m;
            side.isReversed = Dot(Normal(side.map, ToUV(side.map, m)), out) < 0.0;
            return side;
        }

    }

    namespace {

        // ids in the builder; copies: a lone copy lies on all the vertex's faces; edges: per side, the same id but on a
        // parting edge; pinned: a pinned face's pictures, its own face not added
        struct Skin {
            struct Copy {
                uint32_t face = 0, id = 0;
                Vector3 point;
            };
            std::vector<std::vector<Copy>> copies;
            std::vector<std::array<uint32_t, 2>> edges, arcs;
            std::vector<std::optional<SurfaceMap>> tubes;
            std::vector<std::pair<uint32_t, OrientedFace>> added;
            std::vector<std::vector<Shape3dBuilder::Picture>> pinned;
            // bands: per band its moved face and the face that stays; shared: per edge between two pinned faces its pictures
            // there, (face, picture), no edge added; isGone: the faces gone under the move
            std::vector<std::array<uint32_t, 2>> bands;
            std::map<uint32_t, std::vector<std::pair<uint32_t, Shape3dBuilder::Picture>>> shared;
            std::vector<bool> isGone;

            const Copy &CopyOf(uint32_t v, uint32_t f) const {
                if (copies[v].size() == 1)
                    return copies[v].front();
                for (const Copy &c : copies[v])
                    if (c.face == f)
                        return c;
                throw std::invalid_argument("ThickSurface: at vertex " + std::to_string(v) + " round and sharp edges meet in a corner not built yet");
            }
        };

        // the moved faces go into the builder as faceId says, the tubes, bands and balls from `next` on; d: the tubes' move,
        // moves: per face (a parting edge between faces of different moves a band); a pinned face's pictures
        // go into the skin; carriesProps: the moved faces, edges and vertices take their source's
        Skin RoundedOffset(const Shape3d &s, const std::vector<bool> &isTurned, const std::vector<bool> &isGap, const MovedFaces &m, double d,
                           const std::vector<double> &moves, const Corners &cornersAt, Shape3dBuilder &builder, const std::vector<uint32_t> &faceId, uint32_t next,
                           const std::vector<bool> &isPinned, bool carriesProps) {
            const CornerEnds &ends = cornersAt.ends;
            const std::vector<Corner> &corners = cornersAt.at;
            const double r = std::abs(d), sign = d > 0.0 ? 1.0 : -1.0;
            const auto isBand = [&](uint32_t k) { return moves[s.Edges()[k].faces[0]] != moves[s.Edges()[k].faces[1]]; };
            const uint32_t vertices = (uint32_t)s.Vertices().size(), faces = (uint32_t)s.Faces().size();
            const auto outward = [&](uint32_t f, const Vector3 &p) {
                const SurfaceMap &map = s.Faces()[f].Map();
                return Normal(map, ToUV(map, p)) * (isTurned[f] ? -1.0 : 1.0);
            };
            std::vector<std::vector<uint32_t>> edgesAt(vertices);
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
                edgesAt[s.Edges()[k].start].push_back(k);
                if (s.Edges()[k].end != s.Edges()[k].start)
                    edgesAt[s.Edges()[k].end].push_back(k);
            }
            // a vertex's faces grouped by the edges other than the parting ones
            std::vector<std::vector<std::pair<uint32_t, uint32_t>>> groupOf(vertices);
            std::vector<std::vector<Vector3>> copies(vertices);
            for (uint32_t v = 0; v < vertices; ++v) {
                std::vector<uint32_t> at, root;
                for (uint32_t k : edgesAt[v])
                    for (uint32_t f : s.Edges()[k].faces)
                        if (std::find(at.begin(), at.end(), f) == at.end()) {
                            at.push_back(f);
                            root.push_back((uint32_t)root.size());
                        }
                const auto find = [&](uint32_t i) {
                    while (root[i] != i)
                        i = root[i];
                    return i;
                };
                const auto indexOf = [&](uint32_t f) { return (uint32_t)(std::find(at.begin(), at.end(), f) - at.begin()); };
                for (uint32_t k : edgesAt[v])
                    if (!isGap[k] && s.Edges()[k].faces.size() == 2)
                        root[find(indexOf(s.Edges()[k].faces[0]))] = find(indexOf(s.Edges()[k].faces[1]));
                std::vector<uint32_t> roots;
                for (uint32_t i = 0; i < (uint32_t)at.size(); ++i) {
                    const uint32_t g = find(i);
                    std::vector<uint32_t>::iterator known = std::find(roots.begin(), roots.end(), g);
                    if (known == roots.end()) {
                        roots.push_back(g);
                        const uint32_t f = at[i];
                        std::optional<Vector3> point;
                        for (const Shape3dBuilder::Picture &p : m.pictures[f])
                            if (!point && (p.from == v || p.to == v))
                                point = ToXYZ(m.maps[f], p.from == v ? StartOf(p.edge) : EndOf(p.edge));
                        copies[v].push_back(point ? *point : m.points[v]);
                        known = roots.end() - 1;
                    }
                    groupOf[v].push_back({at[i], (uint32_t)(known - roots.begin())});
                }
            }
            const auto group = [&](uint32_t v, uint32_t f) {
                for (const auto &[face, g] : groupOf[v])
                    if (face == f)
                        return g;
                throw std::logic_error("Offset: face " + std::to_string(f) + " is not at vertex " + std::to_string(v));
            };
            std::vector<bool> isCorner(vertices, false);
            for (const auto &[key, at] : ends)
                if (!isCorner[key[0]]) {
                    isCorner[key[0]] = true;
                    copies[key[0]].clear();
                }
            for (const auto &[key, at] : ends)
                if (std::find(copies[key[0]].begin(), copies[key[0]].end(), at) == copies[key[0]].end())
                    copies[key[0]].push_back(at);
            std::vector<std::vector<uint32_t>> copy(vertices);
            for (uint32_t v = 0; v < vertices; ++v)
                for (const Vector3 &p : copies[v])
                    copy[v].push_back(builder.AddVertex(p, carriesProps ? s.Vertices()[v].props : nullptr));
            const auto copyOf = [&](uint32_t v, uint32_t f, std::optional<uint32_t> k) {
                if (!isCorner[v])
                    return copy[v][group(v, f)];
                const CornerEnds::const_iterator e = k ? ends.find({v, f, *k}) : ends.end();
                if (e == ends.end())
                    throw std::invalid_argument("Offset: at vertex " + std::to_string(v) + " round and sharp edges meet in a corner not built yet");
                return copy[v][std::find(copies[v].begin(), copies[v].end(), e->second) - copies[v].begin()];
            };
            std::vector<std::array<uint32_t, 2>> edgeOf(s.Edges().size());
            std::vector<std::array<uint32_t, 2>> arcOf(s.Edges().size());
            std::vector<uint32_t> tubeOf(s.Edges().size(), 0);
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
                const Edge3d &e = s.Edges()[k];
                if (!isGap[k]) {
                    const uint32_t f = e.faces.front();
                    const uint32_t id = builder.AddEdge(copyOf(e.start, f, k), copyOf(e.end, f, k), faceId[CreatorOf(s, e.faces, isPinned)], carriesProps ? e.props : nullptr);
                    edgeOf[k] = {id, id};
                    continue;
                }
                tubeOf[k] = next++;
                for (size_t side = 0; side < 2; ++side)
                    edgeOf[k][side] = builder.AddEdge(copyOf(e.start, e.faces[side], k), copyOf(e.end, e.faces[side], k), faceId[e.faces[side]], carriesProps ? e.props : nullptr);
                if (isBand(k))
                    continue;
                if (!isCorner[e.start])
                    arcOf[k][0] = builder.AddEdge(copyOf(e.start, e.faces[0], k), copyOf(e.start, e.faces[1], k), tubeOf[k]);
                if (!isCorner[e.end])
                    arcOf[k][1] = e.start == e.end ? arcOf[k][0] : builder.AddEdge(copyOf(e.end, e.faces[0], k), copyOf(e.end, e.faces[1], k), tubeOf[k]);
            }
            std::vector<uint32_t> cornerEdge;
            for (const Corner &c : corners) {
                const uint32_t from = copy[c.vertex][std::find(copies[c.vertex].begin(), copies[c.vertex].end(), c.from) - copies[c.vertex].begin()];
                const uint32_t to = copy[c.vertex][std::find(copies[c.vertex].begin(), copies[c.vertex].end(), c.to) - copies[c.vertex].begin()];
                cornerEdge.push_back(builder.AddEdge(from, to, c.parting.size() == 1 && (isPinned.empty() || !isPinned[c.into]) ? faceId[c.into] : tubeOf[c.parting[0]]));
                for (uint32_t k : c.parting)
                    arcOf[k][s.Edges()[k].start == c.vertex ? 0 : 1] = cornerEdge.back();
            }
            std::vector<uint32_t> shellOf(faces, 0);
            for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h)
                for (const OrientedFace &o : s.Shells()[h].faces)
                    shellOf[o.face] = h;
            Skin skin;
            skin.copies.resize(vertices);
            skin.pinned.resize(faces);
            for (uint32_t v = 0; v < vertices; ++v)
                if (!isCorner[v])
                    for (const auto &[f, g] : groupOf[v])
                        skin.copies[v].push_back({f, copy[v][g], copies[v][g]});
            skin.edges = edgeOf;
            skin.arcs = arcOf;
            skin.tubes.resize(s.Edges().size());
            const auto pointAt = [&](uint32_t v, uint32_t f, uint32_t k) { return isCorner[v] ? ends.at({v, f, k}) : copies[v][group(v, f)]; };
            const auto idOf = [&](uint32_t v, const Vector3 &p) { return copy[v][std::find(copies[v].begin(), copies[v].end(), p) - copies[v].begin()]; };
            // the tubes' maps first: the corners' curves lie on them
            struct Tube {
                SurfaceMap map;
                std::vector<Edge> pictures;
                bool isRound = false;
                double across = 0.0, along = 0.0;
            };
            std::vector<std::optional<Tube>> tubes(s.Edges().size());
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
                if (!isGap[k] || isBand(k))
                    continue;
                const Edge3d &e = s.Edges()[k];
                const uint32_t a = e.faces[0], b = e.faces[1];
                const Vector3 start = s.Vertices()[e.start].point, end = s.Vertices()[e.end].point;
                const Vector3 ca = outward(a, start) * sign, cb = outward(b, start) * sign;
                const auto refused = [&]() { return std::invalid_argument("Offset: the round tube about edge " + s.EdgeText(k) + " is not built yet"); };
                std::optional<Edge> onA;
                for (const Edge &p : s.Faces()[a].Domain().Edges().Edges())
                    if (const Properties &q = PropsOf(p); q && q->edge3d == k)
                        onA = p;
                if (!onA)
                    throw refused();
                const Vector3 middle = std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, e.curve);
                const bool isKept = Norm(outward(a, end) * sign - ca) <= ssi::PointRounding(1.0) && Norm(outward(b, end) * sign - cb) <= ssi::PointRounding(1.0);
                Tube t;
                if (e.start != e.end && isKept && Norm(Cross(end - start, middle - start)) <= ssi::PointRounding(Norm(start)) * Norm(end - start)) {
                    const Vector3 along = Normalized(end - start);
                    const double turn = std::atan2(Dot(Cross(ca, cb), along), Dot(ca, cb)), length = Norm(end - start);
                    t.map = CylinderMap{AxisSystem(start, along * (turn > 0.0 ? 1.0 : -1.0), ca), r};
                    t.across = r * std::abs(turn);
                    t.along = turn > 0.0 ? length : -length;
                } else {
                    if (isCorner[e.start] || isCorner[e.end])
                        throw std::invalid_argument("Offset: the round tube about edge " + s.EdgeText(k) + " at a corner of round and sharp edges is not built yet");
                    const std::optional<Border> seen = BorderOf(s.Faces()[a].Map(), *onA);
                    if (!seen || seen->isLine)
                        throw refused();
                    const Vector3 axis = seen->axis, centre = seen->centre;
                    const double rho = seen->radius;
                    if (!(rho > r))
                        throw std::invalid_argument("Offset: the round tube about edge " + s.EdgeText(k) + " reaches its axis (radius " + NumberText(rho) +
                                                    " moved by " + NumberText(d) + "): a spindle torus is not built");
                    const Vector3 radial = Normalized(start - centre - axis * Dot(start - centre, axis)), across = Cross(axis, radial);
                    if (std::abs(Dot(ca, across)) > ssi::PointRounding(1.0) || std::abs(Dot(cb, across)) > ssi::PointRounding(1.0))
                        throw refused();
                    const auto angleOf = [&](const Vector3 &p) { return std::atan2(Dot(p - centre, across), Dot(p - centre, radial)); };
                    const bool isCcw = angleOf(std::visit([](const auto &c) { return c.PointAtFraction(0.25); }, e.curve)) > 0.0;
                    const double last = angleOf(end), turn = 2.0 * std::numbers::pi;
                    const double sweep = e.start == e.end ? (isCcw ? turn : -turn) : isCcw ? (last > 0.0 ? last : last + turn) : (last < 0.0 ? last : last - turn);
                    const double ta = std::atan2(Dot(ca, axis), Dot(ca, radial)), tb = ta + std::remainder(std::atan2(Dot(cb, axis), Dot(cb, radial)) - ta, turn);
                    t.map = TorusMap{AxisSystem(centre, axis, radial), rho, r};
                    t.isRound = true;
                    const double u = (rho + r) * sweep;
                    t.pictures = {Line({0.0, r * ta}, {u, r * ta}), Line({0.0, r * tb}, {u, r * tb}), Line({0.0, r * ta}, {0.0, r * tb}), Line({u, r * ta}, {u, r * tb})};
                }
                tubes[k] = t;
            }
            // a band swept along its first moved face's normal from the lower move (its first moved side) to the higher
            struct Band {
                Side side;
                uint32_t low = 0, high = 0;
            };
            std::vector<std::optional<Band>> bandOf(s.Edges().size());
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
                if (!isGap[k] || !isBand(k))
                    continue;
                const Edge3d &e = s.Edges()[k];
                const uint32_t f = moves[e.faces[0]] != 0.0 ? e.faces[0] : e.faces[1], g = f == e.faces[0] ? e.faces[1] : e.faces[0];
                const uint32_t low = moves[f] < moves[g] ? f : g, high = low == f ? g : f;
                std::optional<Edge> on;
                for (const Edge &p : s.Faces()[f].Domain().Edges().Edges())
                    if (const Properties &q = PropsOf(p); q && q->edge3d == k)
                        on = p;
                if (!on)
                    throw std::logic_error("Offset: edge " + std::to_string(k) + " has no picture on face " + std::to_string(f));
                Side side = SideOf(s, f, isTurned[f], *on, k, {pointAt(e.start, low, k), pointAt(e.end, low, k)}, {pointAt(e.start, high, k), pointAt(e.end, high, k)},
                                   moves[high], -moves[low]);
                side.isReversed = side.isReversed != (moves[f] < moves[g]);
                bandOf[k] = Band{std::move(side), low, high};
            }
            const auto mapOf = [&](uint32_t k) -> const SurfaceMap & { return bandOf[k] ? bandOf[k]->side.map : tubes[k]->map; };
            // two tubes touch at the corner curve's far end
            std::vector<std::array<std::optional<Edge>, 2>> cornerPictures;
            for (const Corner &c : corners) {
                // near: a point of the face's own picture, the curve drawn on the copy beside it
                const auto cut = [&](const SurfaceMap &on, const SurfaceMap &other, const Vertex &near, bool isTouchAtTo) {
                    const Vertex a = NearestCopy(on, c.from, near), b = NearestCopy(on, c.to, a);
                    const std::optional<Edge> e = ssi::CutPicture(on, on, other, on, Line(a, b), c.from, c.to, NearestCopy(on, c.from * 0.875 + c.to * 0.125, a),
                                                                  ssi::fitTolerance, {false, isTouchAtTo});
                    if (!e)
                        throw std::invalid_argument("Offset: the corner at vertex " + std::to_string(c.vertex) + " gives no cut of its tubes and faces");
                    return e;
                };
                const auto middleOf = [&](uint32_t k) { return bandOf[k] ? ToUV(bandOf[k]->side.map, c.from) : Vertex{0.5 * tubes[k]->across, 0.5 * tubes[k]->along}; };
                if (c.parting.size() == 1) {
                    const uint32_t k = c.parting[0];
                    const std::vector<Shape3dBuilder::Picture> &own = m.pictures[c.into];
                    const std::vector<Shape3dBuilder::Picture>::const_iterator beside =
                        std::find_if(own.begin(), own.end(), [&](const Shape3dBuilder::Picture &p) { return p.from == c.vertex || p.to == c.vertex; });
                    const Vertex near = beside->from == c.vertex ? StartOf(beside->edge) : EndOf(beside->edge);
                    cornerPictures.push_back({cut(m.maps[c.into], mapOf(k), near, false), cut(mapOf(k), m.maps[c.into], middleOf(k), false)});
                } else
                    cornerPictures.push_back({cut(mapOf(c.parting[0]), mapOf(c.parting[1]), middleOf(c.parting[0]), true),
                                              cut(mapOf(c.parting[1]), mapOf(c.parting[0]), middleOf(c.parting[1]), true)});
            }
            for (uint32_t f = 0; f < faces; ++f) {
                std::vector<Shape3dBuilder::Picture> pictures;
                for (const Shape3dBuilder::Picture &p : m.pictures[f]) {
                    const uint32_t from = copyOf(p.from, f, p.link), to = copyOf(p.to, f, p.link);
                    if (!p.link)
                        pictures.push_back({p.edge, std::nullopt, from, to});
                    else
                        pictures.push_back({p.edge, isGap[*p.link] ? edgeOf[*p.link][s.Edges()[*p.link].faces[0] == f ? 0 : 1] : edgeOf[*p.link][0], from, to});
                }
                for (size_t i = 0; i < corners.size(); ++i)
                    if (corners[i].parting.size() == 1 && corners[i].into == f)
                        pictures.push_back({*cornerPictures[i][0], cornerEdge[i], idOf(corners[i].vertex, corners[i].from), idOf(corners[i].vertex, corners[i].to)});
                if (!isPinned.empty() && isPinned[f])
                    skin.pinned[f] = std::move(pictures);
                else
                    builder.AddFace(m.maps[f], std::move(pictures), carriesProps ? s.Faces()[f].Domain().Props() : nullptr);
            }
            // a ruling two bands share at a vertex: one edge
            std::map<std::array<uint32_t, 2>, uint32_t> rulingOf;
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
                if (!isGap[k])
                    continue;
                const Edge3d &e = s.Edges()[k];
                const uint32_t a = e.faces[0], b = e.faces[1];
                if (bandOf[k]) {
                    const auto &[band, low, high] = *bandOf[k];
                    const auto sideOf = [&](uint32_t face) { return face == a ? 0 : 1; };
                    std::vector<Shape3dBuilder::Picture> pictures{{band.moved[0], edgeOf[k][sideOf(low)], copyOf(e.start, low, k), copyOf(e.end, low, k)},
                                                                  {band.moved[1], edgeOf[k][sideOf(high)], copyOf(e.start, high, k), copyOf(e.end, high, k)}};
                    if (e.start != e.end || !std::holds_alternative<PlaneMap>(band.map)) {
                        for (size_t end = 0; end < 2; ++end) {
                            const uint32_t v = end == 0 ? e.start : e.end;
                            const std::vector<Corner>::const_iterator c = std::find_if(corners.begin(), corners.end(), [&](const Corner &x) { return x.vertex == v; });
                            if (c != corners.end()) {
                                const Edge &cut = *cornerPictures[c - corners.begin()][1];
                                const uint32_t from = idOf(v, c->from), to = idOf(v, c->to);
                                pictures.push_back(low == a ? Shape3dBuilder::Picture{cut, arcOf[k][end], from, to} : Shape3dBuilder::Picture{ReversedOf(cut), arcOf[k][end], to, from});
                                continue;
                            }
                            const uint32_t from = copyOf(v, low, k), to = copyOf(v, high, k);
                            if (!rulingOf.contains({from, to}))
                                rulingOf[{from, to}] = builder.AddEdge(from, to, tubeOf[k]);
                            arcOf[k][end] = rulingOf[{from, to}];
                            pictures.push_back({band.rulings[end], arcOf[k][end], from, to});
                        }
                        skin.arcs[k] = arcOf[k];
                    }
                    builder.AddFace(band.map, std::move(pictures));
                    skin.added.push_back({shellOf[a], {tubeOf[k], band.isReversed}});
                    skin.bands.push_back({moves[a] != 0.0 ? a : b, moves[a] != 0.0 ? b : a});
                    continue;
                }
                const Tube &t = *tubes[k];
                std::vector<Edge> pictures = t.pictures;
                if (!t.isRound) {
                    const auto uv = [&](const Vector3 &p) { return NearestCopy(t.map, p, Vertex{0.5 * t.across, 0.5 * t.along}); };
                    const Vertex a0 = uv(pointAt(e.start, a, k)), a1 = uv(pointAt(e.end, a, k)), b0 = uv(pointAt(e.start, b, k)), b1 = uv(pointAt(e.end, b, k));
                    pictures = {Line(a0, a1), Line(b0, b1), Line(a0, b0), Line(a1, b1)};
                }
                std::vector<Shape3dBuilder::Picture> around{{pictures[0], edgeOf[k][0], copyOf(e.start, a, k), copyOf(e.end, a, k)},
                                                            {pictures[1], edgeOf[k][1], copyOf(e.start, b, k), copyOf(e.end, b, k)}};
                for (size_t end = 0; end < 2; ++end) {
                    const uint32_t v = end == 0 ? e.start : e.end;
                    if (!isCorner[v])
                        around.push_back({pictures[2 + end], arcOf[k][end], copyOf(v, a, k), copyOf(v, b, k)});
                    for (size_t i = 0; i < corners.size(); ++i)
                        for (size_t j = 0; j < corners[i].parting.size(); ++j)
                            if (corners[i].vertex == v && corners[i].parting[j] == k)
                                around.push_back({*cornerPictures[i][corners[i].parting.size() == 1 ? 1 : j], cornerEdge[i], idOf(v, corners[i].from), idOf(v, corners[i].to)});
                }
                builder.AddFace(t.map, std::move(around));
                skin.added.push_back({shellOf[a], {tubeOf[k], d < 0.0}});
                skin.tubes[k] = t.map;
            }
            for (uint32_t v = 0; v < vertices; ++v) {
                std::vector<uint32_t> parting;
                for (uint32_t k : edgesAt[v])
                    if (isGap[k] && !bandOf[k])
                        parting.push_back(k);
                if (parting.size() < 2 || isCorner[v])
                    continue;
                const Vector3 at = s.Vertices()[v].point;
                const size_t n = copies[v].size();
                if (n < 3 || parting.size() != n)
                    throw std::invalid_argument("Offset: the round corner at vertex " + std::to_string(v) + " is not built yet");
                std::vector<Vector3> c;
                Vector3 towards;
                for (const Vector3 &p : copies[v]) {
                    c.push_back(Normalized(p - at));
                    towards = towards + c.back();
                }
                bool isSquare = n == 3;
                for (size_t i = 0; i < 3; ++i)
                    isSquare = isSquare && std::abs(Dot(c[i], c[(i + 1) % 3])) <= ssi::PointRounding(1.0);
                // any other corner: the ball's piece between great circles, one per edge, drawn about the middle of its corners with the
                // farthest of them on the equator: the piece, however long, stays clear of the picture's poles
                if (!isSquare) {
                    const Vector3 &far = *std::min_element(c.begin(), c.end(), [&](const Vector3 &a, const Vector3 &b) { return Dot(a, towards) < Dot(b, towards); });
                    const SurfaceMap ball = SphereMap{AxisSystem(at, Cross(towards, far), towards), r};
                    std::vector<Shape3dBuilder::Picture> pictures;
                    for (const uint32_t k : parting) {
                        const Edge3d &e = s.Edges()[k];
                        const size_t ga = group(v, e.faces[0]), gb = group(v, e.faces[1]);
                        const Vector3 &pa = copies[v][ga], &pb = copies[v][gb];
                        const auto onBall = [&](const Vector3 &p) { return NearestCopy(ball, p, Vertex{}); };
                        const std::optional<Edge> arc = ssi::CutPicture(ball, ball, PlaneMap{AxisSystem(at, Cross(c[ga], c[gb]), c[ga])}, ball, Line(onBall(pa), onBall(pb)), pa, pb,
                                                                        onBall(pa * 0.875 + pb * 0.125), ssi::fitTolerance);
                        if (!arc)
                            throw std::invalid_argument("Offset: the round corner at vertex " + std::to_string(v) + " could not be drawn on its ball");
                        pictures.push_back({*arc, arcOf[k][e.start == v ? 0 : 1], copy[v][ga], copy[v][gb]});
                    }
                    builder.AddFace(ball, std::move(pictures));
                    skin.added.push_back({shellOf[s.Edges()[parting.front()].faces[0]], {next++, d < 0.0}});
                    continue;
                }
                // the pole on the third group's direction, the turn from the first to the second a quarter counterclockwise
                const size_t first = Dot(Cross(c[0], c[1]), c[2]) > 0.0 ? 0 : 1;
                const double quarter = 0.5 * std::numbers::pi * r;
                const SphereMap ball{AxisSystem(at, c[2], c[first]), r};
                const auto pointOf = [&](size_t g) { return g == 2 ? Vertex{0.0, quarter} : g == first ? Vertex{0.0, 0.0} : Vertex{quarter, 0.0}; };
                std::vector<Shape3dBuilder::Picture> pictures;
                for (uint32_t k : parting) {
                    const Edge3d &e = s.Edges()[k];
                    const size_t ga = group(v, e.faces[0]), gb = group(v, e.faces[1]);
                    Vertex pa = pointOf(ga), pb = pointOf(gb);
                    if (ga == 2)
                        pa.x = pb.x;
                    if (gb == 2)
                        pb.x = pa.x;
                    pictures.push_back({Line(pa, pb), arcOf[k][e.start == v ? 0 : 1], copy[v][ga], copy[v][gb]});
                }
                pictures.push_back({Line({quarter, quarter}, {0.0, quarter}), std::nullopt, copy[v][2], copy[v][2]});
                builder.AddFace(ball, std::move(pictures));
                skin.added.push_back({shellOf[s.Edges()[parting.front()].faces[0]], {next++, d < 0.0}});
            }
            return skin;
        }

        // t: the topology after the collapse (a vanished face's edges collapsed to points, its two contact lines one sharp
        // edge); moved: the kept faces moved, their pictures on t, not sharpened yet; vertexOf, edgeOf: per vertex and edge of s
        // its own in t; kind: per edge of s, 0 kept, 1 collapsed to a point, 2 a vanished face's smooth contact with a kept one
        struct Collapsed {
            Topology t;
            MovedFaces moved;
            std::vector<bool> isSharp;
            std::vector<Properties> pointProps, edgeProps;
            std::vector<uint32_t> vertexOf, edgeOf;
            std::vector<int> kind;
        };

        // a vertex the collapse joins others into takes their properties merged; the edge two contact lines become none
        Collapsed CollapsedOf(const Shape3d &s, const std::vector<bool> &isTurned, const std::vector<bool> &isGone, const std::vector<double> &d, const std::string &call) {
            const uint32_t vertices = (uint32_t)s.Vertices().size(), edges = (uint32_t)s.Edges().size(), faces = (uint32_t)s.Faces().size();
            const auto refused = [&](uint32_t f) {
                return std::invalid_argument(call + ": face " + s.FaceText(f) + " vanishes under the offset and its neighbours are not joined yet");
            };
            const auto outward = [&](uint32_t f, const Vector3 &p) {
                const SurfaceMap &map = s.Faces()[f].Map();
                return Normal(map, ToUV(map, p)) * (isTurned[f] ? -1.0 : 1.0);
            };
            std::vector<uint32_t> root(vertices);
            for (uint32_t v = 0; v < vertices; ++v)
                root[v] = v;
            const auto find = [&](uint32_t v) {
                while (root[v] != v)
                    v = root[v];
                return v;
            };
            // 0: kept, 1: collapsed to a point, 2: a vanished face's smooth contact with a kept one
            std::vector<int> kind(edges, 0);
            for (uint32_t k = 0; k < edges; ++k) {
                const Edge3d &e = s.Edges()[k];
                const bool isAnyGone = std::any_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) { return isGone[f]; });
                if (!isAnyGone)
                    continue;
                const bool isAllGone = std::all_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) { return isGone[f]; });
                const Vector3 middle = std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, e.curve);
                if (e.faces.size() == 2 && !isAllGone && e.faces[0] != e.faces[1]) {
                    const Vector3 a = outward(e.faces[0], middle), b = outward(e.faces[1], middle);
                    if (Norm(Cross(a, b)) <= 1e-6 && Dot(a, b) > 0.0) {
                        kind[k] = 2;
                        continue;
                    }
                }
                kind[k] = 1;
                root[find(e.start)] = find(e.end);
            }
            std::map<std::array<uint32_t, 3>, std::vector<uint32_t>> contacts;
            for (uint32_t k = 0; k < edges; ++k)
                if (kind[k] == 2) {
                    const Edge3d &e = s.Edges()[k];
                    const uint32_t gone = isGone[e.faces[0]] ? e.faces[0] : e.faces[1], a = find(e.start), b = find(e.end);
                    contacts[{gone, std::min(a, b), std::max(a, b)}].push_back(k);
                }
            Topology t;
            std::vector<uint32_t> vertexOf(vertices, 0), edgeOf(edges, 0);
            std::vector<Properties> pointProps, edgeProps;
            for (uint32_t v = 0; v < vertices; ++v)
                if (find(v) == v) {
                    vertexOf[v] = (uint32_t)t.points.size();
                    t.points.push_back(s.Vertices()[v].point);
                    pointProps.push_back(nullptr);
                }
            for (uint32_t v = 0; v < vertices; ++v) {
                vertexOf[v] = vertexOf[find(v)];
                pointProps[vertexOf[v]] = MergedProperties(pointProps[vertexOf[v]], s.Vertices()[v].props);
            }
            for (uint32_t k = 0; k < edges; ++k)
                if (kind[k] == 0) {
                    edgeOf[k] = (uint32_t)t.ends.size();
                    t.ends.push_back({vertexOf[s.Edges()[k].start], vertexOf[s.Edges()[k].end]});
                    t.faces.push_back(s.Edges()[k].faces);
                    t.names.push_back(s.EdgeText(k));
                    edgeProps.push_back(s.Edges()[k].props);
                }
            std::vector<bool> isSharp = SharpEdges(s, isTurned);
            std::vector<bool> isSharpHere;
            for (uint32_t k = 0; k < edges; ++k)
                if (kind[k] == 0)
                    isSharpHere.push_back(isSharp[k]);
            for (const auto &[key, pair] : contacts) {
                const auto keptOf = [&](uint32_t k) { return isGone[s.Edges()[k].faces[0]] ? s.Edges()[k].faces[1] : s.Edges()[k].faces[0]; };
                if (pair.size() != 2 || keptOf(pair[0]) == keptOf(pair[1]))
                    throw refused(key[0]);
                edgeOf[pair[0]] = edgeOf[pair[1]] = (uint32_t)t.ends.size();
                t.ends.push_back({vertexOf[s.Edges()[pair[0]].start], vertexOf[s.Edges()[pair[0]].end]});
                t.faces.push_back({keptOf(pair[0]), keptOf(pair[1])});
                t.names.push_back(std::to_string(t.names.size()));
                edgeProps.push_back(nullptr);
                isSharpHere.push_back(true);
            }
            MovedFaces m = Moved(s, isTurned, d, call, isGone);
            MovedFaces c;
            c.maps = m.maps;
            c.pictures.resize(faces);
            c.points = t.points;
            c.owners.assign(t.points.size(), faces);
            for (uint32_t v = 0; v < vertices; ++v)
                if (find(v) == v) {
                    c.points[vertexOf[v]] = m.points[v];
                    c.owners[vertexOf[v]] = m.owners[v];
                }
            for (uint32_t f = 0; f < faces; ++f) {
                if (isGone[f])
                    continue;
                for (const Shape3dBuilder::Picture &p : m.pictures[f]) {
                    if (p.link && kind[*p.link] == 1)
                        continue;
                    Shape3dBuilder::Picture q{p.edge, p.link ? std::optional(edgeOf[*p.link]) : std::nullopt, vertexOf[p.from], vertexOf[p.to]};
                    if (q.link && q.from != t.ends[*q.link][0]) {
                        q.edge = ReversedOf(q.edge);
                        std::swap(q.from, q.to);
                    }
                    c.pictures[f].push_back(q);
                }
            }
            return {std::move(t), std::move(c), std::move(isSharpHere), std::move(pointProps), std::move(edgeProps), std::move(vertexOf), std::move(edgeOf), std::move(kind)};
        }

        // d: per face (a pinned face's 0); faceId: per face neither pinned nor gone its id, in the order the faces go into the
        // builder; isGone: per face, empty for none (GoneFaces); carriesProps: the moved faces, edges and vertices take their
        // source's
        Skin SkinOf(const Shape3d &s, const std::vector<bool> &isTurned, const std::vector<bool> &isSharp, const std::vector<bool> &isPinned,
                    const std::vector<double> &d, OffsetCorner corners, Shape3dBuilder &builder, const std::vector<uint32_t> &faceId, const std::vector<bool> &isGone,
                    const std::string &call, bool carriesProps) {
            const uint32_t vertices = (uint32_t)s.Vertices().size(), edges = (uint32_t)s.Edges().size(), faces = (uint32_t)s.Faces().size();
            const auto isKept = [&](uint32_t f) { return !isPinned.empty() && isPinned[f]; };
            const auto isOff = [&](uint32_t f) { return !isGone.empty() && isGone[f]; };
            const bool isAnyGone = std::find(isGone.begin(), isGone.end(), true) != isGone.end();
            const bool isAnyPinned = std::find(isPinned.begin(), isPinned.end(), true) != isPinned.end();
            std::vector<bool> isGap(edges, false), isMet = isSharp, isBand(edges, false);
            std::optional<double> gapMove;
            for (uint32_t k = 0; k < edges; ++k) {
                const std::vector<uint32_t> &at = s.Edges()[k].faces;
                if (at.size() != 2 || isOff(at[0]) || isOff(at[1]))
                    continue;
                const double a = d[at[0]], b = d[at[1]];
                if (a != b && !isSharp[k]) {
                    if (((a != 0.0 && b != 0.0) || !isAnyPinned) && !isAnyGone) {
                        isGap[k] = isBand[k] = true;
                        continue;
                    }
                    throw std::invalid_argument(call + ": edge " + s.EdgeText(k) + " joins smoothly faces moved by " + NumberText(a) + " and " + NumberText(b) +
                                                ": not built yet");
                }
                if (corners != OffsetCorner::Round || !isSharp[k] || a == 0.0 || b == 0.0 || ssi::SideOfEdge(s, k).isOuter != (a > 0.0))
                    continue;
                if (a != b || (gapMove && *gapMove != a))
                    throw std::invalid_argument(call + ": the round tube about edge " + s.EdgeText(k) + " between faces moved by different distances is not built yet");
                gapMove = a;
                isGap[k] = true;
                isMet[k] = false;
            }
            const bool isAnyGap = std::find(isGap.begin(), isGap.end(), true) != isGap.end();
            std::vector<uint32_t> gapsAt(vertices, 0), bandsAt(vertices, 0);
            std::vector<bool> isAtMet(vertices, false);
            for (uint32_t k = 0; k < edges; ++k) {
                const Edge3d &e = s.Edges()[k];
                for (uint32_t v : e.start == e.end ? std::vector<uint32_t>{e.start} : std::vector<uint32_t>{e.start, e.end}) {
                    gapsAt[v] += isGap[k] ? 1 : 0;
                    bandsAt[v] += isBand[k] ? 1 : 0;
                    isAtMet[v] = isAtMet[v] || isMet[k];
                }
            }
            // a band runs on along smooth edges, or into one sharp face (CornersOf)
            for (uint32_t v = 0; v < vertices; ++v)
                if (bandsAt[v] > 0 && (gapsAt[v] != bandsAt[v] || (isAtMet[v] && gapsAt[v] > 1)))
                    throw std::invalid_argument(call + ": at vertex " + std::to_string(v) + " a band between faces joined smoothly meets other edges: not built yet");
            if (isAnyGap)
                for (uint32_t k = 0; k < edges; ++k)
                    if (s.Edges()[k].faces.size() == 2 && isKept(s.Edges()[k].faces[0]) && isKept(s.Edges()[k].faces[1]))
                        throw std::invalid_argument(call + ": round corners beside opened faces that meet at edge " + s.EdgeText(k) + " are not built yet");
            if (isAnyGap && !isAnyGone) {
                MovedFaces m = Moved(s, isTurned, d, call);
                const Corners at = CornersOf(s, isGap, isMet, m, std::abs(gapMove ? *gapMove : 0.0), call);
                if (std::find(isMet.begin(), isMet.end(), true) != isMet.end())
                    Sharpened(TopologyOf(s), isMet, m, at.ends, "Offset");
                uint32_t next = 0;
                for (uint32_t f = 0; f < faces; ++f)
                    if (!isKept(f))
                        next = std::max(next, faceId[f] + 1);
                return RoundedOffset(s, isTurned, isGap, m, gapMove ? *gapMove : 0.0, d, at, builder, faceId, next, isPinned, carriesProps);
            }
            if (isAnyGap)
                throw std::invalid_argument(call + ": round corners on a part whose faces vanish are not built yet");
            std::optional<Collapsed> collapsed;
            if (isAnyGone)
                collapsed = CollapsedOf(s, isTurned, isGone, d, call);
            else {
                collapsed = Collapsed{TopologyOf(s), Moved(s, isTurned, d, call), isMet, {}, {}, {}, {}, std::vector<int>(edges, 0)};
                for (uint32_t v = 0; v < vertices; ++v) {
                    collapsed->pointProps.push_back(s.Vertices()[v].props);
                    collapsed->vertexOf.push_back(v);
                }
                for (uint32_t k = 0; k < edges; ++k) {
                    collapsed->edgeProps.push_back(s.Edges()[k].props);
                    collapsed->edgeOf.push_back(k);
                }
            }
            const Topology &t = collapsed->t;
            MovedFaces &m = collapsed->moved;
            if (std::find(collapsed->isSharp.begin(), collapsed->isSharp.end(), true) != collapsed->isSharp.end())
                Sharpened(t, collapsed->isSharp, m, CornerEnds{}, "Offset");
            std::vector<std::optional<uint32_t>> sourceOf(t.ends.size());
            for (uint32_t k = 0; k < edges; ++k)
                if (collapsed->kind[k] == 0)
                    sourceOf[collapsed->edgeOf[k]] = k;
            const auto isBetweenPinned = [&](uint32_t k) { return std::all_of(t.faces[k].begin(), t.faces[k].end(), isKept); };
            std::vector<uint32_t> point, edge(t.ends.size(), 0);
            for (uint32_t v = 0; v < (uint32_t)t.points.size(); ++v)
                point.push_back(builder.AddVertex(m.points[v], carriesProps ? collapsed->pointProps[v] : nullptr));
            for (uint32_t k = 0; k < (uint32_t)t.ends.size(); ++k)
                if (!isBetweenPinned(k))
                    edge[k] = builder.AddEdge(point[t.ends[k][0]], point[t.ends[k][1]], faceId[CreatorOf(s, t.faces[k], isPinned)], carriesProps ? collapsed->edgeProps[k] : nullptr);
            Skin skin;
            for (uint32_t v = 0; v < vertices; ++v)
                skin.copies.push_back({{0, point[collapsed->vertexOf[v]], m.points[collapsed->vertexOf[v]]}});
            for (uint32_t k = 0; k < edges; ++k)
                skin.edges.push_back({edge[collapsed->edgeOf[k]], edge[collapsed->edgeOf[k]]});
            skin.arcs.resize(edges);
            skin.tubes.resize(edges);
            skin.pinned.resize(faces);
            skin.isGone = isGone;
            for (uint32_t f = 0; f < faces; ++f) {
                if (isOff(f))
                    continue;
                std::vector<Shape3dBuilder::Picture> pictures;
                for (const Shape3dBuilder::Picture &p : m.pictures[f]) {
                    if (p.link && isBetweenPinned(*p.link)) {
                        if (!sourceOf[*p.link])
                            throw std::invalid_argument(call + ": opened faces " + s.FaceText(t.faces[*p.link][0]) + " and " + s.FaceText(t.faces[*p.link][1]) +
                                                        " meet where a face vanishes: not built yet");
                        skin.shared[*sourceOf[*p.link]].push_back({f, {p.edge, std::nullopt, point[p.from], point[p.to]}});
                        continue;
                    }
                    pictures.push_back({p.edge, p.link ? std::optional(edge[*p.link]) : std::nullopt, point[p.from], point[p.to]});
                }
                if (isKept(f))
                    skin.pinned[f] = std::move(pictures);
                else
                    builder.AddFace(m.maps[f], std::move(pictures), carriesProps ? s.Faces()[f].Domain().Props() : nullptr);
            }
            return skin;
        }

    }

    namespace {

        // none where nothing vanishes
        Shape3d CollapsedOffset(const Shape3d &s, const std::vector<bool> &isTurned, const std::vector<bool> &isGone, double d, OffsetCorner corners);
        Shape3d MovedSolid(const Shape3d &s, double d, OffsetCorner corners);

        std::optional<Shape3d> WithoutVanished(const Shape3d &s, const std::vector<bool> &isTurned, double d, OffsetCorner corners) {
            const uint32_t faces = (uint32_t)s.Faces().size();
            std::vector<bool> isGone(faces, false);
            for (uint32_t f = 0; f < faces; ++f)
                isGone[f] = ssi::IsGone(s.Faces()[f].Map(), isTurned[f] ? -d : d);
            if (std::find(isGone.begin(), isGone.end(), true) == isGone.end())
                return std::nullopt;
            if (std::find(isGone.begin(), isGone.end(), false) == isGone.end())
                throw std::invalid_argument("Offset: every face vanishes under the offset: nothing is left");
            for (bool isGrown = true; isGrown;) {
                isGrown = false;
                // a cap goes with the face it closes (a pin's top)
                for (uint32_t f = 0; f < faces; ++f) {
                    if (isGone[f])
                        continue;
                    std::vector<const Edge3d *> shared;
                    for (const Edge3d &e : s.Edges())
                        if (e.faces.size() == 2 && e.faces[0] != e.faces[1] && std::find(e.faces.begin(), e.faces.end(), f) != e.faces.end())
                            shared.push_back(&e);
                    if (shared.size() == 1 && shared[0]->start == shared[0]->end && isGone[shared[0]->faces[0] == f ? shared[0]->faces[1] : shared[0]->faces[0]]) {
                        isGone[f] = true;
                        isGrown = true;
                    }
                }
            }
            std::vector<uint32_t> loops;
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
                const Edge3d &e = s.Edges()[k];
                if (e.faces.size() != 2 || isGone[e.faces[0]] == isGone[e.faces[1]])
                    continue;
                const uint32_t gone = isGone[e.faces[0]] ? e.faces[0] : e.faces[1], kept = gone == e.faces[0] ? e.faces[1] : e.faces[0];
                bool isLoop = false;
                for (const Wire &loop : s.Faces()[kept].Domain().Loops())
                    if (loop.Edges().size() == 1)
                        if (const Properties &p = PropsOf(loop.Edges().front()); p && p->edge3d == k)
                            isLoop = true;
                if (!isLoop || e.start != e.end)
                    return CollapsedOffset(s, isTurned, isGone, d, corners);
                loops.push_back(k);
            }
            Shape3dBuilder builder(s, "Offset", isGone, s.Sources(0));
            for (uint32_t k : loops)
                builder.TakeOut(k);
            FaceSources sources;
            Shape3d reduced = builder.Build(nullptr, &sources);
            reduced.Assemble();
            reduced.TakeSolidProps(sources);
            return MovedSolid(reduced, d, corners);
        }

        Shape3d CollapsedOffset(const Shape3d &s, const std::vector<bool> &isTurned, const std::vector<bool> &isGone, double d, OffsetCorner corners) {
            const uint32_t faces = (uint32_t)s.Faces().size();
            Collapsed collapsed = CollapsedOf(s, isTurned, isGone, std::vector<double>(faces, d), "Offset");
            if (corners == OffsetCorner::Round) {
                const std::vector<bool> isSharp = SharpEdges(s, isTurned);
                for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k)
                    if (collapsed.kind[k] == 0 && isSharp[k] && ssi::SideOfEdge(s, k).isOuter == (d > 0.0))
                        throw std::invalid_argument("Offset: round corners on a part whose faces vanish are not built yet");
            }
            const Topology &t = collapsed.t;
            MovedFaces &c = collapsed.moved;
            const std::vector<Properties> &pointProps = collapsed.pointProps, &edgeProps = collapsed.edgeProps;
            Sharpened(t, collapsed.isSharp, c, CornerEnds{}, "Offset");
            std::vector<uint32_t> faceId(faces, 0);
            for (uint32_t f = 0, n = 0; f < faces; ++f)
                faceId[f] = isGone[f] ? 0 : n++;
            Shape3dBuilder builder("Offset");
            for (uint32_t v = 0; v < (uint32_t)c.points.size(); ++v)
                builder.AddVertex(c.points[v], pointProps[v]);
            for (uint32_t k = 0; k < (uint32_t)t.ends.size(); ++k)
                builder.AddEdge(t.ends[k][0], t.ends[k][1], faceId[*std::min_element(t.faces[k].begin(), t.faces[k].end(), [&](uint32_t f, uint32_t g) {
                    return std::pair{CreatorRank(s.Faces()[f].Map()), f} < std::pair{CreatorRank(s.Faces()[g].Map()), g};
                })], edgeProps[k]);
            for (uint32_t f = 0; f < faces; ++f)
                if (!isGone[f])
                    builder.AddFace(c.maps[f], std::move(c.pictures[f]), s.Faces()[f].Domain().Props());
            std::vector<uint32_t> shellId(s.Shells().size(), 0);
            for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h) {
                Shell3d shell;
                for (const OrientedFace &o : s.Shells()[h].faces)
                    if (!isGone[o.face])
                        shell.faces.push_back({faceId[o.face], o.isReversed});
                shellId[h] = builder.AddShell(std::move(shell));
            }
            for (const Solid3d &solid : s.Solids()) {
                Solid3d kept{{}, solid.props};
                for (const OrientedShell &o : solid.shells)
                    kept.shells.push_back({shellId[o.shell], o.isReversed});
                builder.AddSolid(kept);
            }
            return builder.Build();
        }

    }

    namespace {

        Shape3d MovedSolid(const Shape3d &s, double d, OffsetCorner corners) {
        IsFinite("Offset", {d});
        if (corners == OffsetCorner::Chamfer)
            throw std::invalid_argument("Offset: chamfered corners are not built");
        const std::vector<bool> isTurned = TurnedFaces(s, "Offset");
        if (std::optional<Shape3d> done = WithoutVanished(s, isTurned, d, corners))
            return std::move(*done);
        std::vector<bool> isSharp = SharpEdges(s, isTurned), isGap(isSharp.size(), false);
        if (corners == OffsetCorner::Round)
            for (uint32_t k = 0; k < (uint32_t)isSharp.size(); ++k)
                if (isSharp[k] && ssi::SideOfEdge(s, k).isOuter == (d > 0.0)) {
                    isGap[k] = true;
                    isSharp[k] = false;
                }
        MovedFaces m = Moved(s, isTurned, std::vector<double>(s.Faces().size(), d), "Offset");
        const Corners at = CornersOf(s, isGap, isSharp, m, std::abs(d), "Offset");
        if (std::find(isSharp.begin(), isSharp.end(), true) != isSharp.end())
            Sharpened(TopologyOf(s), isSharp, m, at.ends, "Offset");
        Shape3dBuilder builder("Offset");
        if (std::find(isGap.begin(), isGap.end(), true) != isGap.end()) {
            const uint32_t faces = (uint32_t)s.Faces().size();
            std::vector<uint32_t> ids(faces);
            for (uint32_t f = 0; f < faces; ++f)
                ids[f] = f;
            const Skin skin = RoundedOffset(s, isTurned, isGap, m, d, std::vector<double>(faces, d), at, builder, ids, faces, {}, true);
            std::vector<Shell3d> shells = s.Shells();
            for (const auto &[h, o] : skin.added)
                shells[h].faces.push_back(o);
            for (Shell3d &shell : shells)
                builder.AddShell(std::move(shell));
            for (const Solid3d &solid : s.Solids())
                builder.AddSolid(solid);
            return builder.Build();
        }
        for (uint32_t v = 0; v < (uint32_t)m.points.size(); ++v)
            builder.AddVertex(m.points[v], s.Vertices()[v].props);
        for (const Edge3d &e : s.Edges())
            builder.AddEdge(e.start, e.end, CreatorOf(s, e), e.props);
        for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
            builder.AddFace(m.maps[f], std::move(m.pictures[f]), s.Faces()[f].Domain().Props());
        for (const Shell3d &shell : s.Shells())
            builder.AddShell(shell);
        for (const Solid3d &solid : s.Solids())
            builder.AddSolid(solid);
        return builder.Build();
    }


        // item 1: far parts of the offset that collide are detected and raised; the clean-up later. slabOf: per face of r, the face whose proven slab it bounds (the skins and the sides of one face are apart but
        // along their shared edges), none where it is not known
        void CheckCollisions(const Shape3d &r, const std::vector<std::optional<uint32_t>> &slabOf = {}) {
            const uint32_t faces = (uint32_t)r.Faces().size();
            std::vector<std::vector<uint32_t>> verticesOf(faces);
            for (const Edge3d &e : r.Edges())
                for (uint32_t f : e.faces)
                    for (uint32_t v : {e.start, e.end})
                        if (std::find(verticesOf[f].begin(), verticesOf[f].end(), v) == verticesOf[f].end())
                            verticesOf[f].push_back(v);
            const auto alone = [&](uint32_t f) {
                std::vector<bool> isDropped(faces, true);
                isDropped[f] = false;
                return Shape3dBuilder(r, "Offset", isDropped).Build();
            };
            for (uint32_t f = 0; f < faces; ++f)
                for (uint32_t g = f + 1; g < faces; ++g) {
                    if (std::any_of(verticesOf[f].begin(), verticesOf[f].end(), [&](uint32_t v) {
                            return std::find(verticesOf[g].begin(), verticesOf[g].end(), v) != verticesOf[g].end();
                        }))
                        continue;
                    if (!r.Faces()[f].Box().Overlaps(r.Faces()[g].Box(), 0.0))
                        continue;
                    if (f < slabOf.size() && g < slabOf.size() && slabOf[f] && slabOf[f] == slabOf[g])
                        continue;
                    ssi::Cuts cuts;
                    try {
                        cuts = ssi::CutsOf(alone(f), alone(g));
                    } catch (const std::invalid_argument &refused) {
                        throw std::invalid_argument("Offset: whether faces " + r.FaceText(f) + " and " + r.FaceText(g) + " of the result run into each other is not known: " +
                                                    refused.what());
                    }
                    if (cuts.refused)
                        throw std::invalid_argument("Offset: whether faces " + r.FaceText(f) + " and " + r.FaceText(g) +
                                                    " of the result run into each other is not known: " + *cuts.refused);
                    if (std::any_of(cuts.pairs.begin(), cuts.pairs.end(), [](const ssi::PairCut &p) { return !p.pieces.empty(); }))
                        throw std::invalid_argument("Offset: faces " + r.FaceText(f) + " and " + r.FaceText(g) +
                                                    " of the result run into each other: far parts of the offset collide (not cleaned up yet)");
                }
        }

    }

    Shape3d Offset(const Shape3d &s, double d, OffsetCorner corners) {
        s.RefuseInner("Offset");
        Shape3d r = MovedSolid(s, d, corners);
        CheckCollisions(r);
        return r;
    }

    Shape3d OffsetFaces(const Shape3d &s, const std::vector<uint32_t> &faces, double d, OffsetCorner corners) {
        std::vector<bool> isDropped(s.Faces().size(), true);
        for (uint32_t f : faces)
            isDropped[f] = false;
        Shape3d open = s;
        open.Disassemble();
        Shape3d sheet = Shape3dBuilder(open, "Offset", isDropped).Build();
        sheet.Assemble();
        return Offset(sheet, d, corners);
    }

    Shape3d ThickSurface(const Shape3d &s, double t, double t2, OffsetCorner corners) {
        s.RefuseInner("ThickSurface");
        IsFinite("ThickSurface", {t, t2});
        if (!(t >= 0.0 && t2 >= 0.0 && t + t2 > 0.0))
            throw std::invalid_argument("ThickSurface: the thicknesses must not be negative and not both 0");
        const std::vector<bool> isTurned = TurnedFaces(s, "ThickSurface");
        const std::vector<bool> isSharp = SharpEdges(s, isTurned);
        if (corners == OffsetCorner::Chamfer && std::find(isSharp.begin(), isSharp.end(), true) != isSharp.end())
            throw std::invalid_argument("ThickSurface: chamfered corners are not built");
        const uint32_t vertices = (uint32_t)s.Vertices().size(), edges = (uint32_t)s.Edges().size(), faces = (uint32_t)s.Faces().size();
        std::vector<bool> isSlab(faces, false);
        for (uint32_t f = 0; f < faces; ++f)
            if (const BSplineMap *m = std::get_if<BSplineMap>(&s.Faces()[f].Map())) {
                if (!ssi::IsSlabEmbedded(*m, std::max(t, t2)))
                    throw std::invalid_argument("ThickSurface: face " + s.FaceText(f) + " thickened by " + NumberText(std::max(t, t2)) +
                                                ": that it does not run into itself is not proven (a thickness near its curvature radius, its parts "
                                                "close to each other, or a rational or closed face)");
                isSlab[f] = true;
            }
        Shape3dBuilder builder("ThickSurface");
        const auto idsFrom = [&](uint32_t first) {
            std::vector<uint32_t> ids(faces);
            for (uint32_t f = 0; f < faces; ++f)
                ids[f] = first + f;
            return ids;
        };
        const Skin outer = SkinOf(s, isTurned, isSharp, {}, std::vector<double>(faces, t), corners, builder, idsFrom(0), {}, "ThickSurface", true);
        const uint32_t second = faces + (uint32_t)outer.added.size();
        const Skin inner = SkinOf(s, isTurned, isSharp, {}, std::vector<double>(faces, -t2), corners, builder, idsFrom(second), {}, "ThickSurface", true);
        uint32_t next = second + faces + (uint32_t)inner.added.size();
        std::map<std::pair<uint32_t, uint32_t>, uint32_t> rulings;
        const auto rulingOf = [&](uint32_t from, uint32_t to) {
            const auto [at, isNew] = rulings.try_emplace({from, to}, 0);
            if (isNew)
                at->second = builder.AddEdge(from, to, next);
            return at->second;
        };
        std::vector<std::pair<uint32_t, uint32_t>> slabFaces;
        for (uint32_t f = 0; f < faces; ++f)
            if (isSlab[f]) {
                slabFaces.emplace_back(f, f);
                slabFaces.emplace_back(second + f, f);
            }
        std::vector<uint32_t> shellOf(faces, 0);
        for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h)
            for (const OrientedFace &o : s.Shells()[h].faces)
                shellOf[o.face] = h;
        std::vector<bool> isBorder(vertices, false);
        std::vector<std::vector<OrientedFace>> sides(s.Shells().size());
        for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h)
            for (const OrientedFace &o : s.Shells()[h].faces) {
                std::vector<uint32_t> uses;
                for (const Edge &e : s.Faces()[o.face].Domain().Edges().Edges())
                    if (const Properties &p = PropsOf(e); p && p->edge3d)
                        uses.push_back(*p->edge3d);
                for (const Edge &e : s.Faces()[o.face].Domain().Edges().Edges()) {
                    const Properties &p = PropsOf(e);
                    if (!(p && p->edge3d) || s.Edges()[*p->edge3d].faces.size() != 1 || std::count(uses.begin(), uses.end(), *p->edge3d) != 1)
                        continue;
                    const uint32_t k = *p->edge3d;
                    const Edge3d &edge = s.Edges()[k];
                    // a pole's line: no length, no side
                    if (edge.start == edge.end && Norm(std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, edge.curve) - s.Vertices()[edge.start].point) <=
                                                      ssi::PointRounding(Norm(s.Vertices()[edge.start].point)))
                        continue;
                    isBorder[edge.start] = isBorder[edge.end] = true;
                    const Skin::Copy &in0 = inner.CopyOf(edge.start, o.face), &in1 = inner.CopyOf(edge.end, o.face);
                    const Skin::Copy &out0 = outer.CopyOf(edge.start, o.face), &out1 = outer.CopyOf(edge.end, o.face);
                    const Side side = SideOf(s, o.face, isTurned[o.face], e, k, {in0.point, in1.point}, {out0.point, out1.point}, t, t2);
                    std::vector<Shape3dBuilder::Picture> pictures{{side.moved[0], inner.edges[k][0], in0.id, in1.id}, {side.moved[1], outer.edges[k][0], out0.id, out1.id}};
                    const bool isRing = edge.start == edge.end && std::holds_alternative<PlaneMap>(side.map);
                    if (!isRing) {
                        pictures.push_back({side.rulings[0], rulingOf(in0.id, out0.id), in0.id, out0.id});
                        pictures.push_back({side.rulings[1], rulingOf(in1.id, out1.id), in1.id, out1.id});
                    }
                    builder.AddFace(side.map, std::move(pictures));
                    if (isSlab[o.face])
                        slabFaces.emplace_back(next, o.face);
                    sides[h].push_back({next++, side.isReversed});
                }
            }
        for (const auto &[skin, other] : {std::pair{&outer, &inner}, std::pair{&inner, &outer}})
            for (uint32_t k = 0; k < edges; ++k) {
                const Edge3d &e = s.Edges()[k];
                for (size_t end = 0; end < 2; ++end) {
                    const uint32_t v = end == 0 ? e.start : e.end;
                    if (!skin->tubes[k] || !isBorder[v])
                        continue;
                    const Vector3 at = s.Vertices()[v].point;
                    const Skin::Copy &a = skin->CopyOf(v, e.faces[0]), &b = skin->CopyOf(v, e.faces[1]), &c = other->CopyOf(v, e.faces[0]);
                    const Vector3 across = Normalized(std::visit(
                        [&](const auto &map) -> Vector3 {
                            using M = std::decay_t<decltype(map)>;
                            if constexpr (std::is_same_v<M, CylinderMap>)
                                return map.frame.Normal();
                            else if constexpr (std::is_same_v<M, TorusMap>)
                                return Cross(map.frame.Normal(), at - map.frame.Origin());
                            else
                                throw std::logic_error("ThickSurface: the tube about edge " + std::to_string(k) + " is no cylinder and no torus");
                        },
                        *skin->tubes[k]));
                    if (other->CopyOf(v, e.faces[1]).id != c.id || std::abs(Dot(c.point - at, across)) > ssi::PointRounding(Norm(c.point)))
                        throw std::invalid_argument("ThickSurface: the round end of edge " + s.EdgeText(k) + " at the border vertex " + std::to_string(v) +
                                                    " is not plane: not built yet");
                    const PlaneMap cap{AxisSystem(at, across, a.point - at)};
                    const Vertex ua = cap.ToUV(a.point), ub = cap.ToUV(b.point), uc = cap.ToUV(c.point);
                    const bool isOuter = skin == &outer;
                    std::vector<Shape3dBuilder::Picture> pictures{{Arc(ua, ub, {0.0, 0.0}, Dot(Cross(a.point - at, b.point - at), across) > 0.0), skin->arcs[k][end], a.id, b.id}};
                    for (const Skin::Copy *q : {&a, &b}) {
                        const Vertex uq = cap.ToUV(q->point);
                        if (isOuter)
                            pictures.push_back({Line(uc, uq), rulingOf(c.id, q->id), c.id, q->id});
                        else
                            pictures.push_back({Line(uq, uc), rulingOf(q->id, c.id), q->id, c.id});
                    }
                    const Vector3 middle = std::visit([](const auto &curve) { return curve.PointAtFraction(0.5); }, e.curve);
                    builder.AddFace(cap, std::move(pictures));
                    sides[shellOf[e.faces[0]]].push_back({next++, Dot(middle - at, across) > 0.0});
                }
            }
        for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h) {
            if (sides[h].empty())
                throw std::invalid_argument("ThickSurface: shell " + std::to_string(h) + " has no border: a closed shell is not thickened yet");
            Shell3d shell;
            for (const OrientedFace &o : s.Shells()[h].faces) {
                shell.faces.push_back({o.face, isTurned[o.face]});
                shell.faces.push_back({second + o.face, !isTurned[o.face]});
            }
            for (const auto &[g, o] : outer.added)
                if (g == h)
                    shell.faces.push_back(o);
            for (const auto &[g, o] : inner.added)
                if (g == h)
                    shell.faces.push_back({o.face, !o.isReversed});
            shell.faces.insert(shell.faces.end(), sides[h].begin(), sides[h].end());
            builder.AddSolid(Solid3d{{{builder.AddShell(std::move(shell)), false}}});
        }
        Shape3d r = builder.Build();
        std::vector<std::optional<uint32_t>> slabOf(r.Faces().size());
        for (const auto &[g, f] : slabFaces)
            slabOf[g] = f;
        CheckCollisions(r, slabOf);
        return r;
    }

    Shape3d Shell(const Shape3d &s, double t, double outside, const std::vector<uint32_t> &opened, OffsetCorner corners,
                  const std::vector<std::pair<uint32_t, double>> &others, std::vector<uint32_t> *walls) {
        s.RefuseInner("Shell");
        IsFinite("Shell", {t, outside});
        if (!(t >= 0.0 && outside >= 0.0 && t + outside > 0.0))
            throw std::invalid_argument("Shell: the thicknesses must not be negative and not both 0");
        if (s.Solids().empty())
            throw std::invalid_argument("Shell: the shape has no solid");
        for (const Solid3d &solid : s.Solids())
            if (solid.shells.size() != 1)
                throw std::invalid_argument("Shell: a solid with a void is not shelled yet");
        const uint32_t faces = (uint32_t)s.Faces().size();
        std::vector<bool> isOpened(faces, false);
        for (uint32_t f : opened) {
            if (f >= faces)
                throw std::invalid_argument("Shell: the shape has no face " + std::to_string(f));
            isOpened[f] = true;
        }
        std::vector<double> in(faces, -t), out(faces, outside);
        for (const auto &[f, w] : others) {
            if (f >= faces)
                throw std::invalid_argument("Shell: the shape has no face " + std::to_string(f));
            IsFinite("Shell", {w});
            if (!(w > 0.0))
                throw std::invalid_argument("Shell(others=): the thickness of face " + s.FaceText(f) + " is " + NumberText(w) + ", above 0");
            if (isOpened[f])
                throw std::invalid_argument("Shell(others=): face " + s.FaceText(f) + " is opened and has no wall");
            in[f] = -w;
        }
        for (uint32_t f = 0; f < faces; ++f)
            if (isOpened[f])
                in[f] = out[f] = 0.0;
        const std::vector<bool> isTurned = TurnedFaces(s, "Shell");
        const std::vector<bool> isSharp = SharpEdges(s, isTurned);
        if (corners == OffsetCorner::Chamfer && std::find(isSharp.begin(), isSharp.end(), true) != isSharp.end())
            throw std::invalid_argument("Shell: chamfered corners are not built");
        const std::vector<bool> outerGone = GoneFaces(s, isTurned, out), innerGone = GoneFaces(s, isTurned, in);
        // the outer skin's moved faces, the inner skin's, then the face on each opened one
        const auto idsFrom = [&](uint32_t first, const std::vector<bool> &isGone) {
            std::vector<uint32_t> ids(faces, 0);
            for (uint32_t f = 0; f < faces; ++f)
                if (!isOpened[f] && !isGone[f])
                    ids[f] = first++;
            return ids;
        };
        const auto countOf = [&](const std::vector<bool> &isGone) {
            uint32_t n = 0;
            for (uint32_t f = 0; f < faces; ++f)
                n += !isOpened[f] && !isGone[f] ? 1 : 0;
            return n;
        };
        Shape3dBuilder builder("Shell");
        const std::vector<uint32_t> outerIds = idsFrom(0, outerGone);
        const Skin outer = SkinOf(s, isTurned, isSharp, isOpened, out, corners, builder, outerIds, outerGone, "Shell", true);
        const uint32_t second = countOf(outerGone) + (uint32_t)outer.added.size();
        const std::vector<uint32_t> innerIds = idsFrom(second, innerGone);
        // the inner walls, their edges and vertices are new: no properties
        const Skin inner = SkinOf(s, isTurned, isSharp, isOpened, in, corners, builder, innerIds, innerGone, "Shell", false);
        std::vector<uint32_t> rimOf(faces, 0);
        for (uint32_t f = 0, rim = second + countOf(innerGone) + (uint32_t)inner.added.size(); f < faces; ++f)
            if (isOpened[f])
                rimOf[f] = rim++;
        if (walls)
            for (uint32_t f = 0; f < faces; ++f)
                if (!isOpened[f] && !innerGone[f])
                    walls->push_back(innerIds[f]);
        std::vector<std::vector<Shape3dBuilder::Picture>> rims(faces);
        for (uint32_t f = 0; f < faces; ++f)
            if (isOpened[f]) {
                rims[f] = outer.pinned[f];
                rims[f].insert(rims[f].end(), inner.pinned[f].begin(), inner.pinned[f].end());
            }
        for (const auto &[k, there] : outer.shared) {
            const Edge3d &e = s.Edges()[k];
            const auto refused = [&]() {
                return std::invalid_argument("Shell: the opened faces " + s.FaceText(e.faces[0]) + " and " + s.FaceText(e.faces[1]) + " meet at edge " + s.EdgeText(k) +
                                             ": not built yet");
            };
            const auto found = inner.shared.find(k);
            if (e.start == e.end || found == inner.shared.end())
                throw refused();
            std::optional<std::array<uint32_t, 2>> pieces;
            for (const auto &[f, o] : there) {
                const auto i = std::find_if(found->second.begin(), found->second.end(), [&](const auto &x) { return x.first == f; });
                if (i == found->second.end() || Norm(StartOf(o.edge) - StartOf(i->second.edge)) == 0.0 || Norm(EndOf(i->second.edge) - EndOf(o.edge)) == 0.0)
                    throw refused();
                const std::optional<Edge> a = ReEnded(o.edge, StartOf(o.edge), StartOf(i->second.edge)), b = ReEnded(o.edge, EndOf(i->second.edge), EndOf(o.edge));
                if (!a || !b)
                    throw refused();
                if (!pieces)
                    pieces = std::array<uint32_t, 2>{builder.AddEdge(o.from, i->second.from, rimOf[f]), builder.AddEdge(i->second.to, o.to, rimOf[f])};
                rims[f].push_back({*a, (*pieces)[0], o.from, i->second.from});
                rims[f].push_back({*b, (*pieces)[1], i->second.to, o.to});
            }
        }
        // the rim, what remains of an opened face, keeps that face's properties
        for (uint32_t f = 0; f < faces; ++f)
            if (isOpened[f])
                builder.AddFace(s.Faces()[f].Map(), std::move(rims[f]), s.Faces()[f].Domain().Props());
        for (const Solid3d &solid : s.Solids()) {
            const uint32_t h = solid.shells.front().shell;
            const std::vector<OrientedFace> &at = s.Shells()[h].faces;
            const bool isOpen = std::any_of(at.begin(), at.end(), [&](const OrientedFace &o) { return isOpened[o.face]; });
            Shell3d wall, hollow;
            for (const OrientedFace &o : at) {
                if (isOpened[o.face] || !outerGone[o.face])
                    wall.faces.push_back({isOpened[o.face] ? rimOf[o.face] : outerIds[o.face], isTurned[o.face]});
                if (!isOpened[o.face] && !innerGone[o.face])
                    (isOpen ? wall : hollow).faces.push_back({innerIds[o.face], isTurned[o.face] != isOpen});
            }
            for (const auto &[g, o] : outer.added)
                if (g == h)
                    wall.faces.push_back(o);
            for (const auto &[g, o] : inner.added)
                if (g == h)
                    (isOpen ? wall : hollow).faces.push_back({o.face, o.isReversed != isOpen});
            Solid3d hollowed{{{builder.AddShell(std::move(wall)), false}}, solid.props};
            if (!isOpen)
                hollowed.shells.push_back({builder.AddShell(std::move(hollow)), true});
            builder.AddSolid(std::move(hollowed));
        }
        Shape3d r = builder.Build();
        // the two walls of a B-spline face within its proven slab
        std::vector<std::optional<uint32_t>> slabOf(r.Faces().size());
        for (uint32_t f = 0; f < faces; ++f) {
            if (isOpened[f] || outerGone[f] || innerGone[f])
                continue;
            const auto baseOf = [&](uint32_t g) -> const BSplineMap * {
                const OffsetMap *moved = std::get_if<OffsetMap>(&r.Faces()[g].Map());
                return moved ? &moved->base : std::get_if<BSplineMap>(&r.Faces()[g].Map());
            };
            const BSplineMap *a = baseOf(outerIds[f]), *b = baseOf(innerIds[f]);
            if (a && b && a->IsSame(*b) && ssi::IsSlabEmbedded(*a, std::max(-in[f], out[f])))
                slabOf[outerIds[f]] = slabOf[innerIds[f]] = f;
        }
        CheckCollisions(r, slabOf);
        std::vector<std::string> pairs;
        std::string list;
        for (const auto &[f, g] : inner.bands)
            if (const std::string pair = s.FaceText(f) + " (" + SolvedText(-in[f]) + ") and " + s.FaceText(g) + " (" + SolvedText(-in[g]) + ")";
                std::find(pairs.begin(), pairs.end(), pair) == pairs.end()) {
                pairs.push_back(pair);
                list += (list.empty() ? "" : ", ") + pair;
            }
        if (!list.empty())
            Warning() << "Shell: the walls of " << list << " meet tangentially; each face keeps its wall and a band joins the two walls inside (a step). "
                         "For one smooth wall give the neighbour the same thickness (in others=, or leave it out of others= for t)";
        return r;
    }


    Shape3d Thickness(const Shape3d &s, const std::vector<uint32_t> &moved, double t, OffsetCorner corners) {
        s.RefuseInner("Thickness");
        IsFinite("Thickness", {t});
        if (t == 0.0)
            throw std::invalid_argument("Thickness: the distance is 0");
        if (s.Solids().empty())
            throw std::invalid_argument("Thickness: the shape has no solid");
        const uint32_t faces = (uint32_t)s.Faces().size();
        std::vector<double> d(faces, 0.0);
        for (uint32_t f : moved) {
            if (f >= faces)
                throw std::invalid_argument("Thickness: the shape has no face " + std::to_string(f));
            d[f] = t;
        }
        const std::vector<bool> isTurned = TurnedFaces(s, "Thickness");
        const std::vector<bool> isSharp = SharpEdges(s, isTurned);
        if (corners == OffsetCorner::Chamfer && std::find(isSharp.begin(), isSharp.end(), true) != isSharp.end())
            throw std::invalid_argument("Thickness: chamfered corners are not built");
        const std::vector<bool> isGone = GoneFaces(s, isTurned, d);
        std::vector<uint32_t> ids(faces, 0);
        for (uint32_t f = 0, n = 0; f < faces; ++f)
            ids[f] = isGone[f] ? 0 : n++;
        Shape3dBuilder builder("Thickness");
        const Skin skin = SkinOf(s, isTurned, isSharp, {}, d, corners, builder, ids, isGone, "Thickness", true);
        std::vector<Shell3d> shells;
        for (const Shell3d &shell : s.Shells()) {
            shells.emplace_back();
            for (const OrientedFace &o : shell.faces)
                if (!isGone[o.face])
                    shells.back().faces.push_back({ids[o.face], o.isReversed});
        }
        for (const auto &[h, o] : skin.added)
            shells[h].faces.push_back(o);
        for (Shell3d &shell : shells)
            builder.AddShell(std::move(shell));
        for (const Solid3d &solid : s.Solids())
            builder.AddSolid(solid);
        Shape3d r = builder.Build();
        CheckCollisions(r);
        std::vector<std::string> pairs;
        for (const auto &[f, g] : skin.bands)
            if (const std::string pair = s.FaceText(f) + " and " + s.FaceText(g); std::find(pairs.begin(), pairs.end(), pair) == pairs.end())
                pairs.push_back(pair);
        if (!pairs.empty()) {
            std::string list;
            for (const std::string &p : pairs)
                list += (list.empty() ? "" : ", ") + p;
            Warning() << "Thickness: " << list << " meet tangentially; the first of each moves by " << SolvedText(std::abs(t))
                      << ", the second stays, and a band joins them (a step). To move the second as well, give it too "
                         "(propagate=px.Tangent gives the whole tangent chain); to keep it where it is, thicken without the fillet "
                         "between them and adjust its radius afterwards";
        }
        return r;
    }

}
