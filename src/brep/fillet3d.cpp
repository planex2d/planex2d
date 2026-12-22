// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/core/timer.hpp"
#include "planex/brep/fillet3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/edgechamfer.hpp"
#include "planex/brep/fittedmaps.hpp"
#include "planex/brep/g2section.hpp"
#include "planex/brep/plainkind.hpp"
#include "planex/brep/quintichermite.hpp"
#include "planex/brep/rollingballmap.hpp"
#include "planex/brep/setbackpatch.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/boolean/cut.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/ballcut.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/core/properties.hpp"
#include "planex/curves/edge.hpp"
#include "planex/curves/spline.hpp"
#include "planex/shape/measure.hpp"

namespace planex2d {

    namespace {

        Edge ScaledPicture(const Edge &picture, const Vertex &scale) {
            if (scale.x == 1.0 && scale.y == 1.0)
                return picture;
            const auto scaled = [&](const Vertex &p) { return Vertex{p.x * scale.x, p.y * scale.y}; };
            if (const Line *line = std::get_if<Line>(&picture))
                return Line(scaled(line->Start()), scaled(line->End()));
            if (const Spline *spline = std::get_if<Spline>(&picture)) {
                Curve<double, Vertex> c = spline->Segment();
                for (Vertex &p : c.poles)
                    p = scaled(p);
                const bool isLoop = c.poles.front() == c.poles.back();
                const std::vector<double> u = isLoop ? std::vector<double>{c.First(), 0.5 * (c.First() + c.Last()), c.Last()} : std::vector<double>{c.First(), c.Last()};
                std::vector<Vertex> nodes;
                for (const double x : u)
                    nodes.push_back(c.At(x));
                return Spline::FromNodes(c, u, nodes).front();
            }
            throw std::invalid_argument("Fillet: a contact line that is an arc in its face's picture is not built yet on a curved face");
        }

        // the picture of a curve whose points lead (a place in one picture to its place in another) moves: quintic pieces between the curve's own
        // points, their derivatives along the curve by differences, a piece halved where it is a tenth of `supportFit` off half way
        Edge LedPicture(const Edge &picture, const auto &lead) {
            constexpr double h = 1e-4;
            const auto at = [&](double t) { return lead(ExactPointAtFraction(picture, t)); };
            const auto nodeAt = [&](double t) {
                const double c = std::clamp(t, 2.0 * h, 1.0 - 2.0 * h);
                const std::array<Vertex, 5> p{at(c - 2.0 * h), at(c - h), at(c), at(c + h), at(c + 2.0 * h)};
                const Vertex d1 = ((p[3] - p[1]) * 8.0 - (p[4] - p[0])) * (1.0 / (12.0 * h)), d2 = ((p[3] + p[1]) * 16.0 - p[4] - p[0] - p[2] * 30.0) * (1.0 / (12.0 * h * h));
                return std::array<Vertex, 3>{at(t), d1 + d2 * (t - c), d2};
            };
            std::vector<double> nodes;
            std::vector<std::array<Vertex, 3>> places;
            for (int k = 0; k <= 8; ++k) {
                nodes.push_back((double)k / 8.0);
                places.push_back(nodeAt(nodes.back()));
            }
            for (int round = 0;; ++round) {
                const Curve<double, Vertex> c = QuinticHermite(nodes, places);
                std::vector<double> denser{0.0};
                std::vector<std::array<Vertex, 3>> more{places.front()};
                for (size_t i = 0; i + 1 < nodes.size(); ++i) {
                    const double t = 0.5 * (nodes[i] + nodes[i + 1]);
                    if (round < 8 && Norm(c.At(t) - at(t)) > 0.1 * supportFit) {
                        denser.push_back(t);
                        more.push_back(nodeAt(t));
                    }
                    denser.push_back(nodes[i + 1]);
                    more.push_back(places[i + 1]);
                }
                if (denser.size() == nodes.size()) {
                    const bool isLoop = c.poles.front() == c.poles.back();
                    const std::vector<double> u = isLoop ? std::vector<double>{0.0, 0.5, 1.0} : std::vector<double>{0.0, 1.0};
                    std::vector<Vertex> ends;
                    for (const double x : u)
                        ends.push_back(c.At(x));
                    return Spline::FromNodes(c, u, ends).front();
                }
                nodes = std::move(denser);
                places = std::move(more);
            }
        }

        // a point and its foot share (u, v) but for the lengths the radius scales (radius over moved radius); on a cone they
        // share a ruling: no scaling, each foot nearer the tip or farther from it by one length; a circle about the axis stays one
        Edge OnBase(const SurfaceMap &base, const SurfaceMap &moved, double d, const Edge &onMoved) {
            if (const ConeMap *cone = std::get_if<ConeMap>(&base)) {
                const Arc *arc = std::get_if<Arc>(&onMoved);
                const double nearer = d / std::tan(cone->halfAngle);
                const auto foot = [&](const Vertex &p) { return p * (1.0 - nearer / Norm(p)); };
                if (!arc || Norm(arc->Center()) > ssi::fitTolerance)
                    return LedPicture(onMoved, foot);
                return Arc(foot(arc->Start()), foot(arc->End()), Vertex{}, arc->CCW());
            }
            const Vertex scale = std::visit([&](const auto &m) -> Vertex {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, PlaneMap>)
                    return {1.0, 1.0};
                else if constexpr (std::is_same_v<M, CylinderMap>)
                    return {m.radius / (m.radius + d), 1.0};
                else if constexpr (std::is_same_v<M, SphereMap>)
                    return {m.radius / (m.radius + d), m.radius / (m.radius + d)};
                else if constexpr (std::is_same_v<M, TorusMap>)
                    return {(m.majorRadius + m.minorRadius) / (m.majorRadius + m.minorRadius + d), m.minorRadius / (m.minorRadius + d)};
                // a B-spline or offset face moved: the offset kind on the same base, one (U, V) the two scales apart
                else if constexpr (std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap>) {
                    const OffsetMap &onto = std::get<OffsetMap>(moved);
                    return {m.uScale / onto.uScale, m.vScale / onto.vScale};
                } else
                    throw std::invalid_argument("Fillet: a contact line on a fillet face is not built yet");
            }, base);
            return ScaledPicture(onMoved, scale);
        }

        const Edge &PictureOf(const Shape3d &s, uint32_t face, uint32_t edge) {
            for (const Edge &picture : s.Faces()[face].Domain().Edges().Edges())
                if (const Properties &p = PropsOf(picture); p && p->edge3d && *p->edge3d == edge)
                    return picture;
            throw std::invalid_argument("Fillet: edge " + s.EdgeText(edge) + " has no picture on face " + std::to_string(face));
        }

        // a picture that runs over the face's seam (an edge the face holds twice, its two pictures a turn apart): cut there, each piece in the
        // copy the face holds. A cone's seam turns its picture: left as it is
        std::vector<Edge> OverSeams(const Face3d &f, const Edge &picture) {
            std::vector<Vertex> turns;
            for (const Affine2 &g : Seams(f.Map()))
                if (g.m == std::array<double, 4>{1.0, 0.0, 0.0, 1.0})
                    turns.insert(turns.end(), {g.t, g.t * -1.0});
            if (turns.empty())
                return {picture};
            std::map<uint32_t, std::vector<const Edge *>> pictures;
            for (const Edge &e : f.Domain().Edges().Edges())
                if (const Properties &p = PropsOf(e); p && p->edge3d)
                    pictures[*p->edge3d].push_back(&e);
            const Vertex start = StartOf(picture), end = EndOf(picture);
            std::vector<Vertex> crossings;
            for (const auto &[link, held] : pictures)
                for (const Edge *seam : held) {
                    if (held.size() != 2)
                        continue;
                    const double tol = Tol(std::max(LengthScaleOf(picture), LengthScaleOf(*seam)));
                    std::visit([&](const auto &a) {
                        std::visit([&](const auto &b) {
                            ForEachPart(a, [&](const auto &pa) {
                                ForEachPart(b, [&](const auto &pb) {
                                    for (const Vertex &x : CommonPoints(pa, pb, tol))
                                        if (Norm(x - start) > 2.0 * ssi::fitTolerance && Norm(x - end) > 2.0 * ssi::fitTolerance)
                                            crossings.push_back(x);
                                });
                            });
                        }, *seam);
                    }, picture);
                }
            std::vector<Edge> pieces = crossings.empty() ? std::vector<Edge>{picture} : Pieces(picture, crossings);
            for (Edge &piece : pieces) {
                const Vertex middle = ExactPointAtFraction(piece, 0.5);
                if (f.LocateAt(middle) != Where::Outside)
                    continue;
                for (const Vertex &turn : turns)
                    if (f.LocateAt(middle + turn) != Where::Outside) {
                        std::visit([&](auto &c) { c.Translate(turn); }, piece);
                        break;
                    }
            }
            return pieces;
        }

        enum class Along { Before, On, Beyond };

        // p lies on the edge's curve or its run on by construction; the picture's nearest point is one of its ends, to rounding, only off the edge
        // (a contact line ends a radius away from the vertex); a point within the kernel's rounding of the far end is that end
        Along WhereAlong(const Shape3d &s, uint32_t face, uint32_t edge, uint32_t v, const Vector3 &p) {
            const Edge3d &e = s.Edges()[edge];
            const Edge &picture = PictureOf(s, face, edge);
            const Vertex middle = std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, picture);
            const Vertex uv = ExactNearestOn(picture, NearestCopy(s.Faces()[face].Map(), p, middle));
            const Vector3 far = s.Vertices()[e.start == v ? e.end : e.start].point;
            const auto isAt = [&](const Vertex &end) { return Norm(uv - end) <= ssi::PointRounding(Norm(end)); };
            if (isAt(e.start == v ? StartOf(picture) : EndOf(picture)))
                return Along::Before;
            if (isAt(e.start == v ? EndOf(picture) : StartOf(picture)) && !(Norm(p - far) <= ssi::PointRounding(Norm(far))))
                return Along::Beyond;
            return Along::On;
        }

        // the contact line only touches the surface of the face beyond `seam`: the crossing is taken between the pictures
        template <class ContactKind>
        std::optional<Vector3> SeamCrossing(const Shape3d &s, uint32_t on, uint32_t seam, const ContactKind &line, const Vector3 &before, const Vector3 &beyond) {
            const Face3d &f = s.Faces()[on];
            const std::optional<Edge> picture = line.PictureOn(f, line.PointOpposite(before), line.PointOpposite(beyond));
            if (!picture)
                return std::nullopt;
            const Edge &other = PictureOf(s, on, seam);
            const double tol = Tol(std::max(LengthScaleOf(*picture), LengthScaleOf(other)));
            std::optional<Vertex> found;
            std::visit([&](const auto &a) {
                std::visit([&](const auto &b) {
                    ForEachPart(a, [&](const auto &pa) {
                        ForEachPart(b, [&](const auto &pb) {
                            for (const Vertex &x : CommonPoints(pa, pb, tol))
                                found = x;
                        });
                    });
                }, other);
            }, *picture);
            if (!found)
                return std::nullopt;
            // the crossing of the two courses' arcs, put on the exact curves: where their tangent lines at the point's feet meet, four times
            Vertex x = *found;
            const double h = 1e-3 * std::max(LengthScaleOf(*picture), LengthScaleOf(other));
            for (int k = 0; k < 4; ++k) {
                std::array<Vertex, 2> foot, along;
                for (size_t c = 0; c < 2; ++c) {
                    const Edge &curve = c == 0 ? *picture : other;
                    foot[c] = ExactNearestOn(curve, x);
                    const Vertex dx = ExactNearestOn(curve, foot[c] + Vertex{h, 0.0}) - foot[c], dy = ExactNearestOn(curve, foot[c] + Vertex{0.0, h}) - foot[c];
                    along[c] = Norm(dx) > Norm(dy) ? dx : dy;
                }
                const double det = Cross(along[0], along[1]);
                if (!(det != 0.0))
                    break;
                x = foot[0] + along[0] * (Cross(foot[1] - foot[0], along[1]) / det);
            }
            return ToXYZ(f.Map(), x);
        }



    }

    namespace {

        Vector3 OnCurve(const Edge3d &e, double t) {
            return std::visit([&](const auto &c) -> Vector3 {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                    return ToXYZ(c.map, c.curve.ExactPointAtFraction(t));
                else
                    return c.PointAtFraction(t);
            }, e.curve);
        }

        // the edge's faces touch along it: the three surfaces meet in no transversal point, so a sign change in 64 steps,
        // bisected to the last bit
        std::optional<Vector3> RootAlong(const Shape3d &s, uint32_t edge, uint32_t v, const SurfaceMap &map) {
            const Edge3d &e = s.Edges()[edge];
            const double from = e.start == v ? 0.0 : 1.0, step = e.start == v ? 1.0 / 64.0 : -1.0 / 64.0;
            const auto isOutside = [&](double t) { return ssi::EquationNear(map, OnCurve(e, t)).value > 0.0; };
            const bool fromOutside = isOutside(from);
            double a = from, b = from;
            for (int k = 1; k <= 64 && isOutside(b) == fromOutside; ++k) {
                a = b;
                b = from + step * (double)k;
            }
            if (isOutside(b) == fromOutside)
                return std::nullopt;
            for (int k = 0; k < 64; ++k) {
                const double m = 0.5 * (a + b);
                if (m == a || m == b)
                    break;
                (isOutside(m) == fromOutside ? a : b) = m;
            }
            return OnCurve(e, 0.5 * (a + b));
        }

        std::optional<uint32_t> VertexAt(const Shape3d &s, const Vector3 &p) {
            for (uint32_t v = 0; v < (uint32_t)s.Vertices().size(); ++v)
                if (s.Vertices()[v].point == p)
                    return v;
            return std::nullopt;
        }

        // 1e-6: a cut ending where the normals are parallel has no direction of its own, and its curvature, solved across
        // the normals' angle, carries rounding over that angle's sine squared
        bool IsTouchAt(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &p) {
            const auto gradientOf = [&](const SurfaceMap &map) { return ssi::IsParametric(map) ? Normal(map, ToUV(map, p)) : ssi::ImplicitOf(map, p).gradient; };
            const Vector3 ga = gradientOf(a), gb = gradientOf(b);
            return Norm(Cross(ga, gb)) <= 1e-6 * Norm(ga) * Norm(gb);
        }

        // `MeetingPointNear`, a face with no equation among the three by its tangent plane at the point's foot
        std::optional<Vector3> MeetingPoint(const SurfaceMap &a, const SurfaceMap &b, const SurfaceMap &c, const Vector3 &guess) {
            if (!ssi::IsParametric(a) && !ssi::IsParametric(b) && !ssi::IsParametric(c))
                return ssi::MeetingPointNear(a, b, c, guess);
            Vector3 x = guess;
            double previous = std::numeric_limits<double>::infinity();
            for (int k = 0; k < 32; ++k) {
                const ssi::Implicit fa = ssi::EquationNear(a, x), fb = ssi::EquationNear(b, x), fc = ssi::EquationNear(c, x);
                const Vector3 bc = Cross(fb.gradient, fc.gradient), ca = Cross(fc.gradient, fa.gradient), ab = Cross(fa.gradient, fb.gradient);
                const double det = Dot(fa.gradient, bc);
                if (!(det != 0.0))
                    return std::nullopt;
                const Vector3 step = (bc * fa.value + ca * fb.value + ab * fc.value) * (1.0 / det);
                x = x - step;
                const double length = Norm(step);
                if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x)) || length >= 0.5 * previous)
                    break;
                previous = length;
            }
            for (const SurfaceMap *m : {&a, &b, &c})
                if (const ssi::Implicit f = ssi::EquationNear(*m, x); !(std::abs(f.value) <= ssi::PointRounding(Norm(x)) * Norm(f.gradient)))
                    return std::nullopt;
            return x;
        }

        // vertices: one more than edges; faces: per edge, its face on the ball's first surface, then on its second
        struct Chain {
            std::vector<uint32_t> edges, vertices;
            std::vector<std::array<uint32_t, 2>> faces;
            bool isClosed = false;
        };

        Chain TangentChainOf(const Shape3d &s, uint32_t edge, const ssi::EdgeBall &at) {
            const auto isOn = [&](uint32_t f, uint32_t of) { return f == of || ssi::IsOnOneSurface(s.Faces()[f], s.Faces()[of]); };
            const auto facesOf = [&](uint32_t e) -> std::optional<std::array<uint32_t, 2>> {
                const Edge3d &c = s.Edges()[e];
                if (c.faces.size() != 2)
                    return std::nullopt;
                if (isOn(c.faces[0], at.a) && isOn(c.faces[1], at.b))
                    return std::array<uint32_t, 2>{c.faces[0], c.faces[1]};
                if (isOn(c.faces[1], at.a) && isOn(c.faces[0], at.b))
                    return std::array<uint32_t, 2>{c.faces[1], c.faces[0]};
                return std::nullopt;
            };
            const auto nextAt = [&](uint32_t vertex, uint32_t from) {
                std::optional<uint32_t> next;
                for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e)
                    if (e != from && (s.Edges()[e].start == vertex || s.Edges()[e].end == vertex) && facesOf(e)) {
                        if (next)
                            throw std::invalid_argument("Fillet: more than one edge runs on from edge " + s.EdgeText(from) + " at " + PointText(s.Vertices()[vertex].point));
                        next = e;
                    }
                return next;
            };
            const Edge3d &given = s.Edges()[edge];
            Chain chain{{edge}, {given.start, given.end}, {{at.a, at.b}}, given.start == given.end};
            for (uint32_t last = edge; !chain.isClosed;) {
                const std::optional<uint32_t> next = nextAt(chain.vertices.back(), last);
                if (!next)
                    break;
                const Edge3d &e = s.Edges()[*next];
                chain.edges.push_back(*next);
                chain.vertices.push_back(e.start == chain.vertices.back() ? e.end : e.start);
                chain.faces.push_back(*facesOf(*next));
                last = *next;
                if (chain.vertices.back() == chain.vertices.front()) {
                    chain.isClosed = true;
                    return chain;
                }
            }
            for (uint32_t first = edge;;) {
                const std::optional<uint32_t> next = nextAt(chain.vertices.front(), first);
                if (!next)
                    break;
                const Edge3d &e = s.Edges()[*next];
                chain.edges.insert(chain.edges.begin(), *next);
                chain.vertices.insert(chain.vertices.begin(), e.start == chain.vertices.front() ? e.end : e.start);
                chain.faces.insert(chain.faces.begin(), *facesOf(*next));
                first = *next;
            }
            return chain;
        }

        // isFlipped: the stretch's first surface continues the chain's first stretch's second one
        struct Stretch {
            uint32_t edge = 0;
            ssi::EdgeBall at;
            Chain chain;
            bool isFlipped = false;
        };

        Chain Reversed(Chain c) {
            std::reverse(c.edges.begin(), c.edges.end());
            std::reverse(c.vertices.begin(), c.vertices.end());
            std::reverse(c.faces.begin(), c.faces.end());
            return c;
        }

        ssi::EdgeBall BallOf(const Shape3d &s, uint32_t edge, double r, const std::string &call) {
            try {
                return ssi::RollingBallAt(s, edge, r);
            } catch (const std::invalid_argument &x) {
                throw std::invalid_argument(call + ": edge " + s.EdgeText(edge) + ", size " + NumberText(r) + ": " + x.what());
            }
        }

        // the faces the same call's earlier rounds made: no chain runs on to one, but at a vertex named with it in openAt
        struct Avoided {
            std::vector<bool> isFace;
            std::set<std::pair<uint32_t, uint32_t>> openAt;

            bool IsAt(uint32_t face, uint32_t vertex) const { return isFace[face] && !openAt.count({face, vertex}); }
        };

        std::vector<Stretch> TangentStretchesOf(const Shape3d &s, uint32_t edge, const ssi::EdgeBall &first, double r, const Avoided &avoided,
                                                std::vector<bool> &isTaken, std::set<uint32_t> &joints, const std::string &call) {
            std::vector<Stretch> stretches{{edge, first, TangentChainOf(s, edge, first), false}};
            for (const uint32_t e : stretches.front().chain.edges)
                isTaken[e] = true;
            if (stretches.front().chain.isClosed)
                return stretches;
            const auto isSmoothOn = [&](uint32_t f, uint32_t g, const Vector3 &p) { return f == g || IsTouchAt(s.Faces()[f].Map(), s.Faces()[g].Map(), p); };
            for (const bool isForward : {true, false}) {
                const Stretch start = isForward ? stretches.back() : stretches.front();
                uint32_t v = isForward ? start.chain.vertices.back() : start.chain.vertices.front(), from = isForward ? start.chain.edges.back() : start.chain.edges.front();
                std::array<uint32_t, 2> faces = isForward ? start.chain.faces.back() : start.chain.faces.front();
                bool isFlipped = start.isFlipped;
                for (;;) {
                    const Vector3 p = s.Vertices()[v].point;
                    std::optional<uint32_t> next;
                    bool isCrossed = false;
                    for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e) {
                        const Edge3d &x = s.Edges()[e];
                        if (e == from || (x.start != v && x.end != v) || x.faces.size() != 2 || avoided.IsAt(x.faces[0], v) || avoided.IsAt(x.faces[1], v))
                            continue;
                        const bool isAlong = isSmoothOn(x.faces[0], faces[0], p) && isSmoothOn(x.faces[1], faces[1], p);
                        if (!isAlong && !(isSmoothOn(x.faces[0], faces[1], p) && isSmoothOn(x.faces[1], faces[0], p)))
                            continue;
                        if (next)
                            throw std::invalid_argument(call + ": more than one edge runs on tangentially from edge " + s.EdgeText(from) + " at " + PointText(p));
                        next = e;
                        isCrossed = !isAlong;
                    }
                    if (!next)
                        break;
                    if (isTaken[*next]) {
                        if (isForward && *next == stretches.front().chain.edges.front() && v == stretches.front().chain.vertices.front()) {
                            joints.insert(v);
                            return stretches;
                        }
                        throw std::invalid_argument(call + ": the tangent chain of edge " + s.EdgeText(edge) + " runs on to itself at " + PointText(p) + ": not built yet");
                    }
                    const ssi::EdgeBall at = BallOf(s, *next, r, call);
                    if (at.isOuter != first.isOuter)
                        throw std::invalid_argument(call + ": edge " + s.EdgeText(edge) + " runs on tangentially at " + PointText(p) +
                                                    " into an edge turning the other way (an outer edge into an inner one, or back): a blend across it is not built yet");
                    const Edge3d &x = s.Edges()[*next];
                    const bool isAOnFirst = (x.faces[0] == at.a) == !isCrossed;
                    Chain more = TangentChainOf(s, *next, at);
                    if (more.isClosed)
                        throw std::invalid_argument(call + ": the tangent chain of edge " + s.EdgeText(edge) + " runs into a closed edge at " + PointText(p) + ": not built yet");
                    if ((isForward ? more.vertices.front() : more.vertices.back()) != v)
                        more = Reversed(more);
                    for (const uint32_t e : more.edges) {
                        if (isTaken[e])
                            throw std::invalid_argument(call + ": the tangent chain of edge " + s.EdgeText(edge) + " runs on to itself at " + PointText(p) + ": not built yet");
                        isTaken[e] = true;
                    }
                    joints.insert(v);
                    const bool flipped = isAOnFirst ? isFlipped : !isFlipped;
                    v = isForward ? more.vertices.back() : more.vertices.front();
                    from = isForward ? more.edges.back() : more.edges.front();
                    faces = isForward ? more.faces.back() : more.faces.front();
                    isFlipped = flipped;
                    if (isForward)
                        stretches.push_back({*next, at, std::move(more), flipped});
                    else
                        stretches.insert(stretches.begin(), {*next, at, std::move(more), flipped});
                }
            }
            return stretches;
        }

        // foot + along * t: t = 0 opposite the edge's start, t = length opposite its end
        struct StraightContact {
            Vector3 foot, along;
            double length = 0.0, reach = 0.0;

            template <class Accept>
            std::optional<Vector3> EndOn(const SurfaceMap &ending, bool isStart, const Accept &isAccepted) const;
            std::optional<Edge> PictureOn(const Face3d &f, const Vector3 &from, const Vector3 &to) const;
            Vector3 PointOpposite(const Vector3 &p) const { return foot + along * Dot(p - foot, along); }
            // the point s further along the chain than p
            Vector3 Further(const Vector3 &p, double s) const { return p + along * s; }
        };

        // the end surface's equation along the line is a polynomial of degree 4 at most; a touch (an extremum within its
        // rounding of 0) ends the line as a root does: the end face a fillet tangent to this face along its border
        template <class Accept>
        std::optional<Vector3> StraightContact::EndOn(const SurfaceMap &ending, bool isStart, const Accept &isAccepted) const {
            const double end = isStart ? 0.0 : length;
            const auto pointAt = [&](double x) { return foot + along * (end + reach * x); };
            // a B-spline end face: the line's crossings with its surface by the box search (degree 1), outward first
            if (const BSplineMap *m = std::get_if<BSplineMap>(&ending)) {
                BBox3 box;
                box.Grow(pointAt(-1.0));
                box.Grow(pointAt(1.0));
                const BSplineMap::Crossings found = m->CrossingsOf(pointAt, 1, -1.0, 1.0, box);
                if (!found.isSettled)
                    throw std::invalid_argument("Fillet: the contact line runs in the B-spline face at an end, or touches it: not built yet");
                const double inner = (isStart ? 0.5 : -0.5) * length / reach;
                std::vector<double> candidates;
                for (const BSplineMap::Crossing &c : found.at)
                    candidates.push_back(c.t);
                std::sort(candidates.begin(), candidates.end(), [&](double x, double y) { return isStart ? x > y : x < y; });
                for (const double x : candidates)
                    if ((isStart ? x < inner : x > inner) && isAccepted(pointAt(x)))
                        return pointAt(x);
                return std::nullopt;
            }
            if (ssi::IsParametric(ending))
                throw std::invalid_argument("Fillet: a fillet ending on an offset or side face is not built yet");
            std::vector<double> values;
            for (size_t j = 0; j <= 16; ++j)
                values.push_back(ssi::ImplicitOf(ending, pointAt(std::cos(std::numbers::pi * (double)j / 16.0))).value);
            const std::vector<double> form = ssi::ChebyshevOf(values);
            double size = 0.0;
            for (const double c : form)
                size += std::abs(c);
            std::vector<double> candidates = ssi::ChebyshevRoots(form);
            for (const double x : ssi::ChebyshevRoots(ssi::ChebyshevDerivative(form)))
                if (std::abs(ssi::ChebyshevAt(form, x)) <= 1e3 * std::numeric_limits<double>::epsilon() * size)
                    candidates.push_back(x);
            // outward: towards -1 at the start, +1 at the end; the edge's middle lies at +-length / (2 reach)
            const double inner = (isStart ? 0.5 : -0.5) * length / reach;
            std::sort(candidates.begin(), candidates.end(), [&](double x, double y) { return isStart ? x > y : x < y; });
            std::optional<double> found;
            for (const double x : candidates)
                if (!found && (isStart ? x < inner : x > inner) && isAccepted(pointAt(x)))
                    found = x;
            if (!found)
                return std::nullopt;
            double t = end + reach * *found;
            for (int step = 0; step < 4; ++step) {
                const ssi::Implicit f = ssi::ImplicitOf(ending, foot + along * t);
                if (const double slope = Dot(f.gradient, along); std::abs(f.value) > 1e3 * std::numeric_limits<double>::epsilon() * size && slope != 0.0)
                    t -= f.value / slope;
            }
            return foot + along * t;
        }

        // straight in space, but not in a B-spline face's own (u, v): there the cut with the plane through the line across the
        // face
        std::optional<Edge> StraightContact::PictureOn(const Face3d &f, const Vector3 &from, const Vector3 &to) const {
            const Line chord(f.UVOf(from), f.UVOf(to));
            if (!ssi::IsParametric(f.Map()))
                return chord;
            const SurfaceMap across = PlaneMap{AxisSystem(from, Cross(along, f.NormalAt(chord.Start())), along)};
            return ssi::CutPicture(f.Map(), f.Map(), across, f.Map(), chord, from, to, f.UVOf(from * 0.875 + to * 0.125), ssi::fitTolerance);
        }

        // the carrier's seam lies opposite the edge's middle (at the angle pi); the edge's start lies towards angles below
        // pi (towardsStart -1) or above it (+1)
        struct CircleContact {
            SurfaceMap carrier;
            double v = 0.0, towardsStart = -1.0;

            const AxisSystem &Frame() const {
                if (const TorusMap *t = std::get_if<TorusMap>(&carrier))
                    return t->frame;
                return std::get<CylinderMap>(carrier).frame;
            }
            // the carrier's u per radian about the axis
            double Scale() const {
                if (const TorusMap *t = std::get_if<TorusMap>(&carrier))
                    return t->majorRadius + t->minorRadius;
                return std::get<CylinderMap>(carrier).radius;
            }
            Vector3 PointAt(double angle) const { return ToXYZ(carrier, {Scale() * angle, v}); }
            double AngleOf(const Vector3 &p) const { return PositiveAngleOf(Frame().ToHV(p)); }
            template <class Accept>
            std::optional<Vector3> EndOn(const SurfaceMap &ending, bool isStart, const Accept &isAccepted) const;
            std::optional<Edge> PictureOn(const Face3d &f, const Vector3 &from, const Vector3 &to) const { return PictureBetween(f, from, to, AngleOf(from), AngleOf(to)); }
            std::optional<Edge> ClosedPictureOn(const Face3d &f, const Vector3 &at) const {
                return PictureBetween(f, at, at, AngleOf(at), AngleOf(at) + 2.0 * std::numbers::pi);
            }
            std::optional<Edge> PictureBetween(const Face3d &f, const Vector3 &from, const Vector3 &to, double a0, double a1) const;
            Vector3 PointOpposite(const Vector3 &p) const { return PointAt(AngleOf(p)); }
            Vector3 Further(const Vector3 &p, double s) const { return PointAt(AngleOf(p) - towardsStart * s / Scale()); }
        };

        // s: the tangent of half the angle from the quarter's middle, within tan(pi / 8); the end surface's equation times
        // (1 + s^2) to its degree is a polynomial of twice its degree in s
        template <class Accept>
        std::optional<Vector3> CircleContact::EndOn(const SurfaceMap &ending, bool isStart, const Accept &isAccepted) const {
            const double way = isStart ? towardsStart : -towardsStart, half = std::tan(0.125 * std::numbers::pi), scale = Scale();
            // a B-spline end face: a quarter by its angle, x from -1 to 1; the sine and cosine of an eighth of a turn's
            // Chebyshev terms fall below rounding from 14 on
            if (const BSplineMap *m = std::get_if<BSplineMap>(&ending)) {
                for (int quarter = 0; quarter < 2; ++quarter) {
                    const auto pointAt = [&](double x) { return PointAt(std::numbers::pi + way * std::numbers::pi * (0.25 + 0.5 * (double)quarter + 0.25 * x)); };
                    BBox3 box;
                    for (int k = -1; k <= 1; ++k)
                        box.Grow(pointAt((double)k));
                    const double bulge = 0.5 * Norm(box.hi - box.lo);
                    box.lo = box.lo - Vector3{bulge, bulge, bulge};
                    box.hi = box.hi + Vector3{bulge, bulge, bulge};
                    const BSplineMap::Crossings found = m->CrossingsOf(pointAt, 14, -1.0, 1.0, box);
                    if (!found.isSettled)
                        throw std::invalid_argument("Fillet: the contact circle runs in the B-spline face at an end, or touches it: not built yet");
                    for (const BSplineMap::Crossing &c : found.at)
                        if (isAccepted(pointAt(c.t)))
                            return pointAt(c.t);
                }
                return std::nullopt;
            }
            if (ssi::IsParametric(ending))
                throw std::invalid_argument("Fillet: a circular fillet ending on an offset or side face is not built yet");
            const size_t degree = ssi::DegreeOf(ending);
            for (int quarter = 0; quarter < 2; ++quarter) {
                const double middle = std::numbers::pi + way * std::numbers::pi * (0.25 + 0.5 * (double)quarter);
                const auto angleAt = [&](double x) { return middle + 2.0 * std::atan(half * x); };
                std::vector<double> values;
                for (size_t j = 0; j <= 16; ++j) {
                    const double x = std::cos(std::numbers::pi * (double)j / 16.0);
                    double weight = 1.0;
                    for (size_t k = 0; k < degree; ++k)
                        weight *= 1.0 + half * half * x * x;
                    values.push_back(ssi::ImplicitOf(ending, PointAt(angleAt(x))).value * weight);
                }
                const std::vector<double> form = ssi::ChebyshevOf(values);
                double size = 0.0;
                for (const double c : form)
                    size += std::abs(c);
                std::vector<double> candidates = ssi::ChebyshevRoots(form);
                for (const double x : ssi::ChebyshevRoots(ssi::ChebyshevDerivative(form)))
                    if (std::abs(ssi::ChebyshevAt(form, x)) <= 1e3 * std::numeric_limits<double>::epsilon() * size)
                        candidates.push_back(x);
                std::sort(candidates.begin(), candidates.end(), [&](double x, double y) { return way > 0.0 ? x < y : x > y; });
                for (const double x : candidates) {
                    double angle = angleAt(x);
                    if (!isAccepted(PointAt(angle)))
                        continue;
                    for (int step = 0; step < 4; ++step) {
                        const ssi::Implicit f = ssi::ImplicitOf(ending, PointAt(angle));
                        const double slope = Dot(f.gradient, Partials(carrier, {scale * angle, v}).u) * scale;
                        if (std::abs(f.value) > 1e3 * std::numeric_limits<double>::epsilon() * size && slope != 0.0)
                            angle -= f.value / slope;
                    }
                    return PointAt(angle);
                }
            }
            return std::nullopt;
        }

        // of the plane across the axis and the cylinder about it, the one crossing the face more steeply: a plane face across
        // the axis holds the circle's whole plane, a cylinder face about it the whole cylinder
        std::optional<Edge> CircleContact::PictureBetween(const Face3d &f, const Vector3 &from, const Vector3 &to, double a0, double a1) const {
            const AxisSystem &frame = Frame();
            Vector3 centre;
            double radius = 0.0;
            if (const TorusMap *torus = std::get_if<TorusMap>(&carrier)) {
                const double tube = v / torus->minorRadius;
                centre = frame.Origin() + frame.Normal() * (torus->minorRadius * std::sin(tube));
                radius = torus->majorRadius + torus->minorRadius * std::cos(tube);
            } else {
                centre = frame.Origin() + frame.Normal() * v;
                radius = std::get<CylinderMap>(carrier).radius;
            }
            const Vector3 normal = f.NormalAt(f.UVOf(from)), radial = Normalized(from - centre);
            const SurfaceMap across = Norm(Cross(normal, frame.Normal())) >= Norm(Cross(normal, radial))
                                          ? SurfaceMap(PlaneMap{AxisSystem(centre, frame.Normal(), frame.XDirection())})
                                          : SurfaceMap(CylinderMap{AxisSystem(centre, frame.Normal(), frame.XDirection()), radius});
            const double scale = Scale();
            return ssi::CutPicture(f.Map(), f.Map(), across, carrier, Line({scale * a0, v}, {scale * a1, v}), from, to, f.UVOf(PointAt(a0 + 0.125 * (a1 - a0))),
                                   ssi::fitTolerance);
        }

        // the line v = 0 (isFirst) or v = across of the surface through the centre line, which runs from the chain's start
        // less the reach to its end plus the reach
        struct GeneralContact {
            std::shared_ptr<const ssi::RollingBall> ball;
            std::shared_ptr<const ssi::RollingBallSurface> surface;
            bool isFirst = true;
            std::array<Vector3, 2> endCentres;
            Vector3 middle;
            double reach = 0.0;

            const SurfaceMap &Face() const { return isFirst ? ball->A() : ball->B(); }
            double Towards() const { return isFirst ? ball->TowardsA() : ball->TowardsB(); }
            Vector3 CentreOf(const Vector3 &p) const { return p + Normal(Face(), ToUV(Face(), p)) * Towards(); }
            template <class Accept>
            std::optional<Vector3> EndOn(const SurfaceMap &ending, bool isStart, const Accept &isAccepted) const;
            std::optional<Edge> PictureOn(const Face3d &f, const Vector3 &from, const Vector3 &to) const;
            Vector3 PointOpposite(const Vector3 &p) const;
            Vector3 Further(const Vector3 &p, double s) const { return surface->PointAt({surface->UVOf(p).x + s, isFirst ? 0.0 : surface->Across()}); }
        };

        // the moved surfaces' cut may have other branches, holding contact points of other balls: hence the point whose
        // centre lies nearest the end's own
        template <class Accept>
        std::optional<Vector3> GeneralContact::EndOn(const SurfaceMap &ending, bool isStart, const Accept &isAccepted) const {
            const Vector3 at = endCentres[isStart ? 0 : 1], out = at - middle;
            const double half = reach + ball->Radius();
            const ssi::ContactEnds found = ssi::ContactLineEnds(*ball, isFirst, ending, at - Vector3{half, half, half}, at + Vector3{half, half, half}, 200000);
            if (!found.isComplete)
                throw std::invalid_argument("Fillet: the search for where a contact line meets the face at an end did not settle near " + PointText(at));
            std::optional<Vector3> best;
            for (const Vector3 &p : found.points) {
                const Vector3 c = CentreOf(p);
                if (Dot(c - middle, out) > 0.0 && isAccepted(p) && (!best || Norm(c - at) < Norm(CentreOf(*best) - at)))
                    best = p;
            }
            return best;
        }

        // a face's own surface base moved as the ball's surface there is, by d along base's normal (the ball's may be the plane, cylinder or
        // cone the face lies on, its normal the other way round). A thickened surface's side face and a fillet face by their copies
        // (`SupportOf`), whose (U, V) are scale from the picture's own (u, v), on a fillet face the arc's rational parameter besides
        struct MovedFace {
            SurfaceMap base, moved;
            double d = 0.0;
            Vertex scale{1.0, 1.0};
            const RollingBallMap *fillet = nullptr;

            Edge OnFace(const Edge &onMoved) const {
                const Edge picture = ScaledPicture(OnBase(base, moved, d, onMoved), scale);
                return fillet ? LedPicture(picture, [&](const Vertex &own) { return UnfittedUV(*fillet, own); }) : picture;
            }
        };

        // p: a point on both surfaces
        MovedFace MovedAs(const SurfaceMap &face, const SurfaceMap &support, double towards, const Vector3 &p) {
            const double d = Dot(Normal(face, ToUV(face, p)), Normal(support, ToUV(support, p))) < 0.0 ? -towards : towards;
            const NormalSweepMap *side = std::get_if<NormalSweepMap>(&face);
            const RollingBallMap *fillet = std::get_if<RollingBallMap>(&face);
            if (!side && !fillet)
                return {face, ssi::MovedBy(face, d), d};
            const BSplineMap *known = std::get_if<BSplineMap>(&support);
            const BSplineMap copy = known ? *known : side ? SupportOf(*side, supportFit) : SupportOf(*fillet, supportFit);
            return {copy, ssi::MovedBy(copy, d), d, {1.0 / copy.uScale, 1.0 / copy.vScale}, fillet};
        }

        std::optional<Edge> GeneralContact::PictureOn(const Face3d &f, const Vector3 &from, const Vector3 &to) const {
            const MovedFace as = MovedAs(f.Map(), Face(), Towards(), from);
            const SurfaceMap &moved = as.moved;
            const SurfaceMap along = RollingBallMap{surface};
            const double v = isFirst ? 0.0 : surface->Across(), u0 = surface->UVOf(from).x, u1 = surface->UVOf(to).x;
            const std::optional<Edge> onMoved = ssi::CutPicture(moved, ball->MovedA(), ball->MovedB(), along, Line({u0, v}, {u1, v}), CentreOf(from), CentreOf(to),
                                                                ToUV(moved, CentreOf(surface->PointAt({u0 + 0.125 * (u1 - u0), v}))), ssi::fitTolerance);
            if (!onMoved)
                return std::nullopt;
            const Edge picture = as.OnFace(*onMoved);
            // a copy's distance from its face and the picture's own add up: held against the edge's points, the fillet's
            // contact line, under the 1e-7 a shape's check allows
            if (as.scale.x != 1.0 || as.scale.y != 1.0) {
                const Spline *spline = std::get_if<Spline>(&picture);
                const size_t steps = 4 * (spline ? std::max<size_t>(8, spline->Segment().poles.size() / 7) : 8);
                for (size_t k = 0; k <= steps; ++k) {
                    const Vector3 x = ToXYZ(f.Map(), ExactPointAtFraction(picture, (double)k / (double)steps));
                    if (const double off = Norm(surface->PointAt({surface->UVOf(x).x, v}) - x); !(off <= ssi::fitTolerance))
                        throw std::invalid_argument("Fillet: the contact line on a face known by its fitted copy lies " + NumberText(off, 2) + " off it near " + PointText(x));
                }
            }
            return picture;
        }

        Vector3 GeneralContact::PointOpposite(const Vector3 &p) const {
            const std::optional<ssi::CutPoint> c = ball->CentreNear(p, middle - p);
            if (!c)
                throw std::invalid_argument("Fillet: no ball of radius " + NumberText(ball->Radius()) + " touches both faces at " + PointText(p));
            return isFirst ? ball->OnA(c->x) : ball->OnB(c->x);
        }

        // a border of a chamfer along a curved edge
        struct BorderContact {
            std::shared_ptr<const EdgeChamfer> chamfer;
            size_t side = 0;

            template <class Accept>
            std::optional<Vector3> EndOn(const SurfaceMap &ending, bool isStart, const Accept &isAccepted) const {
                return chamfer->EndOn(ending, side, isStart, isAccepted);
            }
            std::optional<Edge> PictureOn(const Face3d &f, const Vector3 &from, const Vector3 &to) const { return chamfer->PictureOn(f.Map(), side, from, to); }
            Vector3 PointOpposite(const Vector3 &p) const {
                const std::optional<Vector3> x = chamfer->PointOpposite(p, side);
                if (!x)
                    throw std::invalid_argument("Chamfer: the face has no point at the chamfer's length across the edge at " + PointText(p));
                return *x;
            }
            Vector3 Further(const Vector3 &p, double s) const { return chamfer->Further(p, side, s); }
        };

        using ContactLine = std::variant<StraightContact, CircleContact, GeneralContact, BorderContact>;

        // a contact line's end on a thickened surface's side face: first on the plane, cylinder or cone it is, or on its copy, then put on the
        // face itself along the line by the secant rule; beyond: how far past its borders the copy runs on
        template <class Accept>
        std::optional<Vector3> EndOnSide(const ContactLine &line, const SurfaceMap &side, bool isStart, double beyond, const Accept &isAccepted) {
            const std::optional<PlainKind> kind = PlainKindOf(side);
            const SurfaceMap wall = kind ? kind->map : SurfaceMap(SupportOf(std::get<NormalSweepMap>(side), supportFit, beyond));
            const std::optional<Vector3> end = std::visit([&](const auto &l) { return l.EndOn(wall, isStart, isAccepted); }, line);
            if (!end || !std::holds_alternative<BSplineMap>(wall))
                return end;
            const auto further = [&](double s) { return s == 0.0 ? *end : std::visit([&](const auto &l) { return l.Further(*end, s); }, line); };
            const auto off = [&](double s) { return ssi::EquationNear(side, further(s)).value; };
            double s0 = 0.0, f0 = off(s0), s1 = 1e-4, f1 = off(s1);
            for (int k = 0; k < 8 && f1 != f0; ++k) {
                const double next = s1 - f1 * (s1 - s0) / (f1 - f0);
                s0 = s1;
                f0 = f1;
                s1 = next;
                f1 = off(s1);
                if (!(std::abs(f1) < std::abs(f0)) || std::abs(f1) <= ssi::PointRounding(0.0))
                    break;
            }
            return further(std::abs(f1) < std::abs(f0) ? s1 : s0);
        }

        // a contact line's end on a general fillet face, whose equation is no polynomial: walked outwards from a point of the line up to reach, each
        // step no longer than the distance to the fillet's tube (nearer to its centre line than the radius or farther), so that none jumps over
        // it, but at least a 256th of the radius. Two crossings within such a least step are a line that grazes the tube, no deeper than that
        // step squared over the radius: a place that near the tube with no crossing beside it is refused. A crossing is bisected to the
        // last bit; the first on the face between its two contact lines (no wall beyond them, however smoothly it runs on)
        template <class Accept>
        std::optional<Vector3> EndOnFillet(const ContactLine &line, const ssi::RollingBallSurface &wall, bool isStart, const Vector3 &from, double reach, const Accept &isAccepted) {
            const double r = wall.Ball().Radius(), least = r / 256.0, graze = least * least / r;
            const auto at = [&](double s) { return std::visit([&](const auto &l) { return l.Further(from, isStart ? -s : s); }, line); };
            const auto gapAt = [&](const Vector3 &x) { return std::sqrt(std::max(0.0, wall.EquationAt(x).value + r * r)) - r; };
            const auto refuse = [&](const Vector3 &x) { throw std::invalid_argument("Fillet: a contact line grazes a fillet face near " + PointText(x) + " instead of ending on it: not built yet"); };
            double a = 0.0;
            Vector3 xa = at(a);
            double ga = gapAt(xa);
            bool isBeside = false;
            while (a < reach) {
                const double most = std::max(std::abs(ga), least);
                double step = std::min(most, reach - a);
                Vector3 xb = at(a + step);
                while (Norm(xb - xa) > most) {
                    step *= 0.5;
                    xb = at(a + step);
                }
                const double b = a + step, gb = gapAt(xb);
                const bool isCrossing = (ga > 0.0) != (gb > 0.0);
                if (std::abs(ga) < graze && !isBeside && !isCrossing)
                    refuse(xa);
                if (isCrossing) {
                    double lo = a, hi = b;
                    for (double m = 0.5 * (lo + hi); m != lo && m != hi; m = 0.5 * (lo + hi))
                        ((gapAt(at(m)) > 0.0) == (ga > 0.0) ? lo : hi) = m;
                    const Vector3 p = at(hi);
                    const Vertex uv = wall.UVOf(p);
                    if (uv.y >= -ssi::fitTolerance && uv.y <= wall.Across() + ssi::fitTolerance && Norm(wall.PointAt(uv) - p) <= ssi::fitTolerance && isAccepted(p))
                        return p;
                }
                isBeside = isCrossing;
                a = b;
                xa = xb;
                ga = gb;
            }
            return std::nullopt;
        }

        // lines: on the faces of the ball's first surface, then of its second; fixed: a cylinder or a torus, else the face is
        // made from surface once the ends are known; middle: (u, v) near the face's middle, for the copies; isAway: the
        // face's normal points away from the ball's centre
        struct ChainFillet {
            uint32_t edge = 0;
            Chain chain;
            ssi::EdgeBall at;
            std::array<ContactLine, 2> lines;
            std::optional<SurfaceMap> fixed;
            std::shared_ptr<const ssi::RollingBallSurface> surface;
            Vertex middle;
            bool isAway = true;
            bool isChamfer = false;
            bool isCurvature = false;
        };

        SurfaceMap FaceOf(const ChainFillet &c) { return c.fixed ? *c.fixed : SurfaceMap(RollingBallMap{c.surface}); }

        // the ball's centre opposite the point d along a curved edge from its start (isFromStart) or its end; d past the corner's own ball:
        // the first point of the edge, in 64 steps along it, whose normal plane holds that centre
        Vector3 StopOn(const Shape3d &s, const ssi::RollingBall &ball, uint32_t edge, bool isFromStart, double d, const Vector3 &corner) {
            const Edge3d &e = s.Edges()[edge];
            const double length = e.Length();
            const auto along = [&](double share) { return isFromStart ? share : 1.0 - share; };
            const auto isBefore = [&](double share) { return Dot(corner - e.PointAlong(along(share)), e.TangentAlong(along(share))) * (isFromStart ? 1.0 : -1.0) > 0.0; };
            double lo = 0.0, hi = 0.0;
            while (hi < 1.0 && isBefore(hi)) {
                lo = hi;
                hi += 1.0 / 64.0;
            }
            for (int k = 0; k < 50; ++k)
                (isBefore(0.5 * (lo + hi)) ? lo : hi) = 0.5 * (lo + hi);
            if (!(d > hi * length) || !(d < length))
                throw std::invalid_argument("Fillet: the setback " + NumberText(d) + " on edge " + s.EdgeText(edge) + " is not between the corner ball's reach " + NumberText(hi * length) +
                                            " and the edge's length " + NumberText(length));
            const Vector3 p = e.PointAlong(along(d / length));
            const std::optional<ssi::CutPoint> near = ball.CentreNear(p, e.TangentAlong(along(d / length)));
            const std::optional<ssi::CutPoint> stop = near ? ball.CentreOf(p, near->x) : std::nullopt;
            if (!stop)
                throw std::invalid_argument("Fillet: the fillet of edge " + s.EdgeText(edge) + " has no ball at its setback " + NumberText(d));
            return stop->x;
        }

        struct Corner {
            Vector3 centre;
            std::map<uint32_t, Vector3> touch;
            bool isOuter = true;
            // stops: by chain end 2 j + k; setback: the mean of the given values
            std::map<size_t, Vector3> stops;
            double setback = 0.0;

            Vector3 StopOf(size_t end) const {
                const auto found = stops.find(end);
                return found == stops.end() ? centre : found->second;
            }

            void SetBack(const Shape3d &s, const std::vector<ChainFillet> &chains, const std::vector<std::pair<size_t, size_t>> &list, uint32_t v,
                         const std::map<uint32_t, double> &values) {
                const Vector3 at = s.Vertices()[v].point;
                double sum = 0.0;
                for (const auto &[j, k] : list) {
                    const uint32_t edge = k == 0 ? chains[j].chain.edges.front() : chains[j].chain.edges.back();
                    for (const uint32_t f : k == 0 ? chains[j].chain.faces.front() : chains[j].chain.faces.back())
                        if (std::holds_alternative<NormalSweepMap>(s.Faces()[f].Map()))
                            throw std::invalid_argument("Fillet: a setback corner on face " + std::to_string(f) + ", a thickened surface's side face, is not built yet");
                    const auto value = values.find(edge);
                    if (value == values.end())
                        throw std::invalid_argument("Fillet: the setbacks at " + PointText(at) + " give no value for edge " + s.EdgeText(edge));
                    const Edge3d &e = s.Edges()[edge];
                    if (!e.IsLine()) {
                        stops.emplace(2 * j + k, StopOn(s, chains[j].at.ball, edge, e.start == v, value->second, centre));
                        sum += value->second;
                        continue;
                    }
                    const Vector3 far = s.Vertices()[e.start == v ? e.end : e.start].point, along = Normalized(far - at);
                    const double reach = Dot(centre - at, along);
                    if (!(value->second > reach) || !(value->second < Norm(far - at)))
                        throw std::invalid_argument("Fillet: the setback " + NumberText(value->second) + " on edge " + s.EdgeText(edge) + " is not between the corner ball's reach " +
                                                    NumberText(reach) + " and the edge's length " + NumberText(Norm(far - at)));
                    const std::optional<ssi::CutPoint> stop = chains[j].at.ball.CentreOf(at + along * value->second, centre + along * (value->second - reach));
                    if (!stop)
                        throw std::invalid_argument("Fillet: the fillet of edge " + s.EdgeText(edge) + " has no ball at its setback " + NumberText(value->second));
                    stops.emplace(2 * j + k, stop->x);
                    sum += value->second;
                }
                setback = sum / (double)list.size();
            }
        };

        uint32_t NearestVertex(const Shape3d &s, const Vector3 &p) {
            uint32_t nearest = 0;
            for (uint32_t v = 1; v < (uint32_t)s.Vertices().size(); ++v)
                if (Norm(s.Vertices()[v].point - p) < Norm(s.Vertices()[nearest].point - p))
                    nearest = v;
            return nearest;
        }

        // two tangent chains' ends meeting at an angle, no round between them (a wing's trailing edge): the faces beside them (own) meet in the
        // edge crease, the third (shared) lies under both. The two fillet faces cut each other from q, where one ball touches all three
        // faces, up to m, the end of the contact line of ends[0], the first to reach the crease; from there the fillet of ends[1] is cut by
        // own[0] up to its own contact line's end t on the crease. m = t: both contact lines end there. isPast: at a crease turning the other way
        // m lies on own[0]'s surface past the crease, which the contact line of ends[0] leaves at p: own[0] gains the corner p, m, t, the end of
        // the higher fillet
        struct Mitre {
            std::array<std::pair<size_t, size_t>, 2> ends;
            std::array<uint32_t, 2> own{};
            uint32_t shared = 0;
            Vector3 q, m, t, p;
            bool isEven = false, isPast = false;

            // the contact point of a chain's end on a face beside it
            Vector3 ContactOf(size_t j, uint32_t face) const { return face == shared ? q : ends[0].first == j && face == own[0] ? (isPast ? p : m) : t; }
        };

        std::map<uint32_t, Mitre> MitresOf(const Shape3d &s, const std::vector<ChainFillet> &chains, double r, const std::set<uint32_t> &joints,
                                           const std::map<uint32_t, std::vector<std::pair<size_t, size_t>>> &endsAt) {
            std::map<uint32_t, Mitre> out;
            for (const auto &[v, list] : endsAt) {
                if (list.size() != 2 || joints.count(v) || chains[list[0].first].isChamfer || chains[list[0].first].isCurvature)
                    continue;
                const Vector3 at = s.Vertices()[v].point;
                const std::string where = "Fillet: two tangent chains of several faces meet at " + PointText(at);
                const auto sidesOf = [&, &list = list](size_t i) { return list[i].second == 0 ? chains[list[i].first].chain.faces.front() : chains[list[i].first].chain.faces.back(); };
                const std::array<std::array<uint32_t, 2>, 2> sides{sidesOf(0), sidesOf(1)};
                Mitre mitre;
                mitre.ends = {list[0], list[1]};
                size_t common = 0;
                for (size_t a = 0; a < 2; ++a)
                    for (size_t b = 0; b < 2; ++b)
                        if (sides[0][a] == sides[1][b]) {
                            mitre.shared = sides[0][a];
                            mitre.own = {sides[0][1 - a], sides[1][1 - b]};
                            ++common;
                        }
                const auto isCrease = [&](const Edge3d &e) {
                    return (e.start == v || e.end == v) && e.faces.size() == 2 && std::is_permutation(e.faces.begin(), e.faces.end(), mitre.own.begin());
                };
                if (common != 1 || std::count_if(s.Edges().begin(), s.Edges().end(), isCrease) != 1 || chains[list[0].first].at.isOuter != chains[list[1].first].at.isOuter)
                    throw std::invalid_argument(where + ", but not over one common face and beside one common edge: not built yet");
                const auto lineOn = [&](size_t i, uint32_t face) -> const ContactLine & { return chains[mitre.ends[i].first].lines[sides[mitre.ends[i] == list[0] ? 0 : 1][0] == face ? 0 : 1]; };
                const auto endOn = [&](size_t i, uint32_t face, const SurfaceMap &surface) {
                    // both walls end at the crease: a B-spline wall's surface a tenth of the radius longer there
                    const SurfaceMap wall = ssi::IsParametric(surface) ? ssi::BallSupportOf(surface, 0.0, {{at, 0.1 * r}}).first : surface;
                    const Chain &chain = chains[mitre.ends[i].first].chain;
                    const bool isStart = mitre.ends[i].second == 0;
                    const Vector3 inside = OnCurve(s.Edges()[isStart ? chain.edges.front() : chain.edges.back()], 0.5);
                    const RollingBallMap *fillet = std::get_if<RollingBallMap>(&wall);
                    const std::optional<Vector3> p = fillet ? EndOnFillet(lineOn(i, face), *fillet->surface, isStart, std::visit([&](const auto &l) { return l.PointOpposite(inside); }, lineOn(i, face)),
                                                                          Norm(at - inside) + 8.0 * r, [](const Vector3 &) { return true; })
                                                     : std::visit([&](const auto &l) { return l.EndOn(wall, mitre.ends[i].second == 0, [](const Vector3 &) { return true; }); }, lineOn(i, face));
                    if (!p)
                        throw std::invalid_argument(where + ", and a contact line does not end where the two meet: not built yet");
                    return *p;
                };
                const std::array<Vector3, 2> reached{endOn(0, mitre.own[0], s.Faces()[mitre.own[1]].Map()), endOn(1, mitre.own[1], s.Faces()[mitre.own[0]].Map())};
                mitre.isEven = Norm(reached[0] - reached[1]) <= ssi::fitTolerance;
                mitre.m = mitre.t = reached[0];
                if (!mitre.isEven) {
                    const size_t last = Norm(reached[0] - at) < Norm(reached[1] - at) ? 1 : 0;
                    mitre.t = reached[last];
                    if (last == 0) {
                        std::swap(mitre.ends[0], mitre.ends[1]);
                        std::swap(mitre.own[0], mitre.own[1]);
                    }
                    mitre.m = endOn(0, mitre.own[0], FaceOf(chains[mitre.ends[1].first]));
                    mitre.p = reached[1 - last];
                    mitre.isPast = s.Faces()[mitre.own[0]].Locate(mitre.m) == Where::Outside;
                }
                const auto movedOf = [&](size_t i, uint32_t face) {
                    const ssi::RollingBall &ball = chains[list[i].first].at.ball;
                    return sides[i][0] == face ? ball.MovedA() : ball.MovedB();
                };
                const std::vector<SurfaceMap> moved{movedOf(0, mitre.shared), movedOf(0, sides[0][0] == mitre.shared ? sides[0][1] : sides[0][0]),
                                                    movedOf(1, sides[1][0] == mitre.shared ? sides[1][1] : sides[1][0])};
                // the ball lies r over the tangent of half the angle past the vertex: the box grown until it holds one
                std::optional<Vector3> centre;
                // a B-spline or fillet wall: Newton from the point the faces' tangent planes at the vertex, moved with them, share
                if (std::any_of(moved.begin(), moved.end(), [](const SurfaceMap &m) { return ssi::IsParametric(m) || std::holds_alternative<RollingBallMap>(m); })) {
                    std::vector<SurfaceMap> planes;
                    for (const SurfaceMap &m : moved) {
                        const Vertex uv = ToUV(m, at);
                        planes.push_back(PlaneMap{AxesAlong(ToXYZ(m, uv), Normal(m, uv))});
                    }
                    if (const std::optional<Vector3> guess = ssi::MeetingPointNear(planes[0], planes[1], planes[2], at))
                        centre = MeetingPoint(moved[0], moved[1], moved[2], *guess);
                    if (!centre)
                        throw std::invalid_argument(where + ", and no ball of radius " + NumberText(r) + " was found that touches their three faces");
                }
                for (double half = 2.0 * r; !centre && half <= 512.0 * r; half *= 2.0) {
                    const ssi::BallCentres found = ssi::CommonBalls(moved, at - Vector3{half, half, half}, at + Vector3{half, half, half}, 20000);
                    if (!found.isComplete)
                        throw std::invalid_argument(where + ": the search for the ball of radius " + NumberText(r) + " touching their three faces did not finish");
                    for (const Vector3 &c : found.centres)
                        if (!centre || Norm(c - at) < Norm(*centre - at))
                            centre = c;
                }
                if (!centre)
                    throw std::invalid_argument(where + ", and no ball of radius " + NumberText(r) + " touches their three faces");
                const ssi::RollingBall &ball = chains[list[0].first].at.ball;
                mitre.q = sides[0][0] == mitre.shared ? ball.OnA(*centre) : ball.OnB(*centre);
                out.emplace(v, mitre);
            }
            return out;
        }

        // the cut of two fillet faces from q (where one ball touches both faces beside it) to top in the picture of on: it runs far along the sharper the
        // angle, no straight line there. At seven places across, the first along on, from top's side to a quarter past q, that lies on the other
        // (its equation's sign, in 32 steps, bisected); the straight line where one is not found
        Edge RidgeGuide(const SurfaceMap &on, const SurfaceMap &other, const Vertex &q, const Vertex &top) {
            std::vector<Vertex> places{q};
            for (int k = 1; k < 8; ++k) {
                const double v = q.y + (top.y - q.y) * (double)k / 8.0;
                const auto placeAt = [&](double f) { return Vertex{top.x + (q.x - top.x) * f, v}; };
                const auto isOutside = [&](double f) { return ssi::EquationNear(other, ToXYZ(on, placeAt(f))).value > 0.0; };
                const bool isBefore = isOutside(0.0);
                double lo = 0.0, hi = 0.0;
                for (int i = 1; i <= 40 && isOutside(hi) == isBefore; ++i) {
                    lo = hi;
                    hi = (double)i / 32.0;
                }
                if (isOutside(hi) == isBefore)
                    return Line(q, top);
                for (int i = 0; i < 40; ++i)
                    (isOutside(0.5 * (lo + hi)) == isBefore ? lo : hi) = 0.5 * (lo + hi);
                places.push_back(placeAt(hi));
            }
            places.push_back(top);
            const std::vector<Spline> through = Spline::Through(places, false, Tol(Norm(top - q)), {});
            return through.size() == 1 ? Edge(through.front()) : Edge(Line(q, top));
        }

        std::map<uint32_t, Corner> CornersOf(const Shape3d &s, const std::vector<ChainFillet> &chains, double r, const std::set<uint32_t> &joints,
                                              const Setbacks &setbacks, const std::map<uint32_t, std::vector<std::pair<size_t, size_t>>> &endsAt, const std::map<uint32_t, Mitre> &mitres) {
            std::map<uint32_t, Corner> corners;
            for (const auto &[v, list] : endsAt) {
                if (list.size() == 1 || joints.count(v) || mitres.count(v))
                    continue;
                const Vector3 at = s.Vertices()[v].point;
                if (list.size() != 3)
                    throw std::invalid_argument("Fillet: " + std::to_string(list.size()) + " of the rounded edges meet at " + PointText(at) +
                                                ": a corner of three is built, " + (list.size() == 2 ? std::string("two meeting at an angle") : std::string("more")) + " not yet");
                std::map<uint32_t, SurfaceMap> moved;
                for (const auto &[j, k] : list) {
                    if (chains[j].isChamfer)
                        throw std::invalid_argument("Fillet: three chamfered edges meet at " + PointText(at) + ": that corner is not built yet");
                    const std::array<uint32_t, 2> &sides = k == 0 ? chains[j].chain.faces.front() : chains[j].chain.faces.back();
                    moved.try_emplace(sides[0], chains[j].at.ball.MovedA());
                    moved.try_emplace(sides[1], chains[j].at.ball.MovedB());
                    if (chains[j].at.isOuter != chains[list.front().first].at.isOuter)
                        throw std::invalid_argument("Fillet: inner and outer edges meet at " + PointText(at) + ": a corner of them is not built yet");
                }
                if (moved.size() != 3)
                    throw std::invalid_argument("Fillet: the three rounded edges at " + PointText(at) + " do not lie between three faces");
                std::vector<SurfaceMap> maps;
                for (const auto &[f, map] : moved)
                    maps.push_back(map);
                // the ball touches the three faces within the corner's edges
                Vector3 lo = at, hi = at;
                for (const auto &[j, k] : list) {
                    const std::vector<uint32_t> &along = chains[j].chain.vertices;
                    const Vector3 next = s.Vertices()[k == 0 ? along[1] : along[along.size() - 2]].point;
                    lo = {std::min(lo.x, next.x), std::min(lo.y, next.y), std::min(lo.z, next.z)};
                    hi = {std::max(hi.x, next.x), std::max(hi.y, next.y), std::max(hi.z, next.z)};
                }
                const Vector3 margin{r, r, r};
                const ssi::BallCentres found = ssi::CommonBalls(maps, lo - margin, hi + margin, 20000);
                if (!found.isComplete)
                    throw std::invalid_argument("Fillet: the search for the ball of radius " + NumberText(r) + " touching the three faces at " + PointText(at) +
                                                " did not finish");
                std::optional<Vector3> centre;
                for (const Vector3 &c : found.centres)
                    if (!centre || Norm(c - at) < Norm(*centre - at))
                        centre = c;
                if (!centre)
                    throw std::invalid_argument("Fillet: no ball of radius " + NumberText(r) + " touches the three faces at " + PointText(at));
                Corner corner{*centre, {}, chains[list.front().first].at.isOuter};
                for (const auto &[j, k] : list) {
                    const std::array<uint32_t, 2> &sides = k == 0 ? chains[j].chain.faces.front() : chains[j].chain.faces.back();
                    corner.touch.try_emplace(sides[0], chains[j].at.ball.OnA(*centre));
                    corner.touch.try_emplace(sides[1], chains[j].at.ball.OnB(*centre));
                }
                if (const auto given = setbacks.find(v); given != setbacks.end())
                    corner.SetBack(s, chains, list, v, given->second);
                corners.emplace(v, std::move(corner));
            }
            for (const auto &[v, values] : setbacks)
                if (!corners.count(v))
                    throw std::invalid_argument("Fillet: vertex " + std::to_string(v) + " is no corner where three of the rounded edges meet: it takes no setback");
            return corners;
        }

        // border: arcs and the faces' conics alternating, each starting where the one before ends; of: an arc's chain end
        // (2 j + k), a conic's face
        struct SetbackRing {
            std::vector<SetbackBorder> border;
            std::vector<size_t> of;
            Vector3 centre, toward;
        };

        // a plane's picture is affine: the halves keep the weights; on a curved face the conic is one of the picture
        std::array<Edge, 2> ConicHalvesOn(const Face3d &f, const SetbackBorder &c) {
            const double w = c.weight, h = 0.5 * (1.0 + w);
            const Vertex p0 = c.face ? c.uv[0] : f.UVOf(c.points[0]), p1 = c.face ? c.uv[1] : f.UVOf(c.points[1]), p2 = c.face ? c.uv[2] : f.UVOf(c.points[2]);
            const Vertex middle = (p0 + p1 * (2.0 * w) + p2) * (1.0 / (2.0 + 2.0 * w));
            const std::array<std::array<Vertex, 3>, 2> poles{{{p0, (p0 + p1 * w) * (1.0 / (1.0 + w)), middle}, {middle, (p1 * w + p2) * (1.0 / (1.0 + w)), p2}}};
            const std::array<std::array<double, 3>, 2> weights{{{1.0, h, h}, {h, h, 1.0}}};
            const auto half = [&](size_t i) -> Edge {
                Curve<double, Vertex> curve;
                curve.degree = 2;
                curve.knots = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
                curve.poles.assign(poles[i].begin(), poles[i].end());
                curve.weights.assign(weights[i].begin(), weights[i].end());
                const std::vector<Spline> pieces = Spline::FromCurve(curve);
                if (pieces.size() != 1)
                    throw std::logic_error("Fillet: a setback corner's conic fell into " + std::to_string(pieces.size()) + " pieces");
                return pieces.front();
            };
            return {half(0), half(1)};
        }

        // [end][side]; endFace: none at a corner or a joint; isEnding: the side's face ends at the contact point, else it runs
        // on past the vertex; isBeyond: the line ended on a face further along the side face's border than the vertex; isOnSeam: where that face runs
        // on smoothly from the side's own
        struct ChainEnds {
            std::array<std::array<std::optional<uint32_t>, 2>, 2> endFace;
            std::array<std::array<Vector3, 2>, 2> contact;
            std::array<std::array<bool, 2>, 2> isEnding{}, isBeyond{}, isOnSeam{};
        };

        // an arc's plane normal towards the vertex; a conic's weight a circle's
        SetbackRing SetbackRingOf(const Shape3d &s, const std::vector<ChainFillet> &chains, const std::vector<ChainEnds> &ends,
                                  const std::vector<std::pair<size_t, size_t>> &list, uint32_t v, const Corner &corner, double r) {
            const Vector3 at = s.Vertices()[v].point;
            std::vector<SetbackBorder> arcs, conics;
            std::vector<size_t> arcOf, conicOf;
            std::map<uint32_t, std::vector<std::array<Vector3, 2>>> onFace;
            for (const auto &[j, k] : list) {
                const Vector3 c = corner.stops.at(2 * j + k);
                const std::array<Vector3, 2> &contact = ends[j].contact[k];
                const Vector3 a = contact[0] - c, b = contact[1] - c, normal = Normalized(Cross(a, b));
                const double weight = std::sqrt(0.5 * (1.0 + Dot(a, b) / (Norm(a) * Norm(b))));
                arcs.push_back({{contact[0], c + Normalized(a + b) * (Norm(a) / weight), contact[1]}, weight, true, Dot(normal, at - c) > 0.0 ? normal : normal * -1.0});
                arcOf.push_back(2 * j + k);
                const std::array<uint32_t, 2> &sides = k == 0 ? chains[j].chain.faces.front() : chains[j].chain.faces.back();
                for (size_t side = 0; side < 2; ++side) {
                    // on a curved face along the end arc's plane normal, which the fillet and the face both have in their tangent plane there
                    const Vector3 toCorner = std::visit([&](const auto &l) { return l.PointOpposite(at); }, chains[j].lines[side]) - contact[side];
                    const bool isPlane = std::holds_alternative<PlaneMap>(s.Faces()[sides[side]].Map());
                    onFace[sides[side]].push_back({contact[side], isPlane ? toCorner : normal * (Dot(normal, toCorner) < 0.0 ? -1.0 : 1.0)});
                }
            }
            for (const auto &[f, pair] : onFace) {
                const auto &[p0, d0] = pair.front();
                const auto &[p2, d2] = pair.back();
                const Face3d &on = s.Faces()[f];
                if (pair.size() == 2 && !std::holds_alternative<PlaneMap>(on.Map())) {
                    const auto inPicture = [&](const Vertex &uv, const Vector3 &d) {
                        const SurfacePartials p = Partials(on.Map(), uv);
                        const double e = Dot(p.u, p.u), g = Dot(p.u, p.v), h = Dot(p.v, p.v), det = e * h - g * g, a = Dot(p.u, d), b = Dot(p.v, d);
                        return Vertex{(h * a - g * b) / det, (e * b - g * a) / det};
                    };
                    const Vertex a = on.UVOf(p0), b = NearestCopy(on.Map(), p2, a), da = inPicture(a, d0), db = inPicture(b, d2);
                    const double way = Cross(da, db), x = Cross(b - a, db) / way, y = Cross(b - a, da) / way;
                    if (!(x > 0.0) || !(y > 0.0))
                        throw std::invalid_argument("Fillet: the setback corner's border on face " + std::to_string(f) + " at " + PointText(at) + " does not close: not built yet");
                    const Vertex m = a + da * x;
                    SetbackBorder conic{{p0, ToXYZ(on.Map(), m), p2}, std::sqrt(0.5 * (1.0 + Dot(m - a, b - m) / (Norm(m - a) * Norm(b - m)))), false, {},
                                        std::make_shared<const SurfaceMap>(on.Map()), {a, m, b}};
                    conic.normal = Normal(on.Map(), ToUV(on.Map(), conic.PointAt(0.5)));
                    conics.push_back(std::move(conic));
                    conicOf.push_back(f);
                    continue;
                }
                const Vector3 across = Cross(d0, d2);
                const double a = Dot(Cross(p2 - p0, d2), across) / Dot(across, across), b = Dot(Cross(p2 - p0, d0), across) / Dot(across, across);
                if (pair.size() != 2 || !(a > 0.0) || !(b > 0.0))
                    throw std::invalid_argument("Fillet: the setback corner's border on face " + std::to_string(f) + " at " + PointText(at) + " does not close: not built yet");
                const Vector3 p1 = p0 + d0 * a;
                conics.push_back({{p0, p1, p2}, std::sqrt(0.5 * (1.0 + Dot(Normalized(p1 - p0), Normalized(p2 - p1)))), false, Normal(s.Faces()[f].Map(), Vertex{})});
                conicOf.push_back(f);
            }
            SetbackRing ring{{arcs.front()}, {arcOf.front()}};
            std::vector<bool> isArcUsed(arcs.size(), false), isConicUsed(conics.size(), false);
            isArcUsed.front() = true;
            while (ring.border.size() < arcs.size() + conics.size()) {
                const Vector3 end = ring.border.back().points[2];
                const bool isArc = !ring.border.back().isArc;
                const std::vector<SetbackBorder> &pool = isArc ? arcs : conics;
                std::vector<bool> &isUsed = isArc ? isArcUsed : isConicUsed;
                std::optional<size_t> next;
                for (size_t i = 0; i < pool.size(); ++i)
                    if (!isUsed[i] && (pool[i].points[0] == end || pool[i].points[2] == end))
                        next = i;
                if (!next)
                    throw std::invalid_argument("Fillet: the setback corner's border at " + PointText(at) + " does not close");
                SetbackBorder curve = pool[*next];
                if (curve.points[2] == end) {
                    std::swap(curve.points[0], curve.points[2]);
                    std::swap(curve.uv[0], curve.uv[2]);
                }
                isUsed[*next] = true;
                ring.border.push_back(curve);
                ring.of.push_back(isArc ? arcOf[*next] : conicOf[*next]);
            }
            if (!(ring.border.back().points[2] == ring.border.front().points[0]))
                throw std::invalid_argument("Fillet: the setback corner's border at " + PointText(at) + " does not close");
            ring.toward = Normalized(corner.centre - at);
            const double reach = Norm(corner.centre - at), near = reach - r, far = reach * corner.setback / r - corner.setback;
            // the fullness of the reference corner
            constexpr double share = 0.21;
            ring.centre = at + ring.toward * (near + share * (far - near));
            return ring;
        }

        // a piece's pictures run from point `from` to point `to`
        struct Spine {
            std::vector<Vector3> points;
            struct Piece {
                size_t from = 0, to = 0;
                std::array<Edge, 2> pictures;
            };
            std::vector<Piece> pieces;
        };

        // the material between the two faces and the fillet: taken off at an outer edge, added at an inner one. caps: a plane beyond the
        // part in place of an end's face, its normal away from the chain
        Shape3d ToolOf(const Shape3d &s, const std::array<uint32_t, 2> &sides, const Spine &spine, const ChainFillet &c, const ChainEnds &e, const SurfaceMap &fillet,
                       const std::array<std::optional<SurfaceMap>, 2> &caps = {}) {
            for (size_t k = 0; k < 2; ++k)
                if (!caps[k] && (!e.endFace[k][0] || e.endFace[k][0] != e.endFace[k][1] || e.isBeyond[k][0] || e.isBeyond[k][1]))
                    throw std::invalid_argument("Fillet: a feature beside edge " + s.EdgeText(c.edge) + ", whose end is no single face: not built yet");
            Shape3dBuilder builder("Fillet");
            std::vector<uint32_t> vertexOf;
            for (const Vector3 &p : spine.points)
                vertexOf.push_back(builder.AddVertex(p));
            const std::array<uint32_t, 2> corner{vertexOf.front(), vertexOf.back()};
            std::array<std::array<uint32_t, 2>, 2> touch{};
            for (size_t k = 0; k < 2; ++k)
                for (size_t side = 0; side < 2; ++side)
                    touch[k][side] = builder.AddVertex(e.contact[k][side]);
            std::array<std::vector<Shape3dBuilder::Picture>, 5> pictures;
            for (const Spine::Piece &piece : spine.pieces) {
                const uint32_t link = builder.AddEdge(vertexOf[piece.from], vertexOf[piece.to], 0);
                for (size_t side = 0; side < 2; ++side)
                    pictures[side].push_back({piece.pictures[side], link, vertexOf[piece.from], vertexOf[piece.to]});
            }
            const auto onFillet = [&](const Vector3 &p) { return NearestCopy(fillet, p, c.middle); };
            for (size_t side = 0; side < 2; ++side) {
                const Vector3 &from = e.contact[0][side], &to = e.contact[1][side];
                const std::optional<Edge> onSide = std::visit([&](const auto &l) { return l.PictureOn(s.Faces()[sides[side]], from, to); }, c.lines[side]);
                if (!onSide)
                    throw std::invalid_argument("Fillet: the contact line beside edge " + s.EdgeText(c.edge) + " could not be drawn");
                const uint32_t link = builder.AddEdge(touch[0][side], touch[1][side], (uint32_t)side);
                pictures[side].push_back({*onSide, link, touch[0][side], touch[1][side]});
                const Vertex a = onFillet(from), b = onFillet(to);
                pictures[2].push_back({std::holds_alternative<ConeMap>(fillet) ? Edge(Arc(a, b, Vertex{}, Cross(a, onFillet((from + to) * 0.5)) > 0.0)) : Edge(Line(a, b)), link,
                                       touch[0][side], touch[1][side]});
            }
            const std::array<SurfaceMap, 2> ending{caps[0] ? *caps[0] : s.Faces()[*e.endFace[0][0]].Map(), caps[1] ? *caps[1] : s.Faces()[*e.endFace[1][0]].Map()};
            for (size_t k = 0; k < 2; ++k) {
                const SurfaceMap &onEnd = ending[k];
                // every picture on one face in its domain's copy
                const auto inEnd = [&](const Vector3 &p) { return caps[k] ? ToUV(onEnd, p) : s.Faces()[*e.endFace[k][0]].UVOf(p); };
                const Vector3 vertex = k == 0 ? spine.points.front() : spine.points.back();
                for (size_t side = 0; side < 2; ++side) {
                    const SurfaceMap &onSide = s.Faces()[sides[side]].Map();
                    const Vector3 &p = e.contact[k][side];
                    const Vertex sideFrom = s.Faces()[sides[side]].UVOf(vertex), sideTo = NearestCopy(onSide, p, sideFrom), endFrom = inEnd(vertex), endTo = NearestCopy(onEnd, p, endFrom);
                    const std::optional<Edge> alongSide = ssi::CutPicture(onSide, onSide, onEnd, onSide, Line(sideFrom, sideTo), vertex, p, NearestCopy(onSide, vertex * 0.875 + p * 0.125, sideFrom), ssi::fitTolerance);
                    const std::optional<Edge> alongEnd = ssi::CutPicture(onEnd, onSide, onEnd, onEnd, Line(endFrom, endTo), vertex, p, NearestCopy(onEnd, vertex * 0.875 + p * 0.125, endFrom), ssi::fitTolerance);
                    if (!alongSide || !alongEnd)
                        throw std::invalid_argument("Fillet: the end beside edge " + s.EdgeText(c.edge) + " from " + PointText(vertex) + " to " + PointText(p) + " could not be drawn on " +
                                                    (alongSide ? "the end's face" : "its own face"));
                    const uint32_t link = builder.AddEdge(corner[k], touch[k][side], (uint32_t)side);
                    pictures[side].push_back({*alongSide, link, corner[k], touch[k][side]});
                    pictures[3 + k].push_back({*alongEnd, link, corner[k], touch[k][side]});
                }
                const Vector3 &from = e.contact[k][0], &to = e.contact[k][1];
                const Vertex endFrom = inEnd(from), endTo = NearestCopy(onEnd, to, endFrom);
                const Edge chord = Line(endFrom, endTo);
                const std::array<bool, 2> isTouch{IsTouchAt(fillet, onEnd, from), IsTouchAt(fillet, onEnd, to)};
                const std::optional<Edge> cutOnEnd = ssi::CutPicture(onEnd, fillet, onEnd, onEnd, chord, from, to, NearestCopy(onEnd, from * 0.875 + to * 0.125, endFrom), ssi::fitTolerance, isTouch);
                const std::optional<Edge> cutOnFillet = ssi::CutPicture(fillet, fillet, onEnd, onEnd, chord, from, to, onFillet(from * 0.875 + to * 0.125), ssi::fitTolerance, isTouch);
                if (!cutOnEnd || !cutOnFillet)
                    throw std::invalid_argument("Fillet: the fillet's end beside edge " + s.EdgeText(c.edge) + " could not be drawn");
                const uint32_t link = builder.AddEdge(touch[k][0], touch[k][1], 2);
                pictures[2].push_back({*cutOnFillet, link, touch[k][0], touch[k][1]});
                pictures[3 + k].push_back({*cutOnEnd, link, touch[k][0], touch[k][1]});
            }
            const std::array<SurfaceMap, 5> maps{s.Faces()[sides[0]].Map(), s.Faces()[sides[1]].Map(), fillet, ending[0], ending[1]};
            const auto isReversedIn = [&](uint32_t face) {
                for (const Shell3d &h : s.Shells())
                    for (const OrientedFace &o : h.faces)
                        if (o.face == face)
                            return o.isReversed;
                throw std::invalid_argument("Fillet: face " + std::to_string(face) + " is in no shell");
            };
            // the tool faces out of its material: material taken off as the part on the faces it shares with it, the other way on the
            // fillet face (which the rounded part faces with isOuter != isAway); material added the other way round but on the ends
            const bool isAdded = !c.at.isOuter;
            const std::array<bool, 5> isReversed{isReversedIn(sides[0]) != isAdded, isReversedIn(sides[1]) != isAdded, (c.at.isOuter == c.isAway) != isAdded,
                                                 !caps[0] && isReversedIn(*e.endFace[0][0]), !caps[1] && isReversedIn(*e.endFace[1][0])};
            Shell3d shell;
            for (uint32_t f = 0; f < 5; ++f) {
                builder.AddFace(maps[f], std::move(pictures[f]));
                shell.faces.push_back({f, isReversed[f]});
            }
            builder.AddShell(shell);
            Shape3d tool = builder.Build();
            tool.Assemble();
            if (const std::vector<std::string> problems = tool.Check(); !problems.empty() || tool.Solids().empty())
                throw std::invalid_argument("Fillet: the material taken off beside edge " + s.EdgeText(c.edge) + " gives no valid solid" +
                                            (problems.empty() ? std::string() : " (" + problems.front() + ")"));
            return tool;
        }

        Spine SpineOf(const Shape3d &s, const ChainFillet &c) {
            const Chain &chain = c.chain;
            const std::array<uint32_t, 2> sides = chain.faces.front();
            Spine spine;
            for (size_t i = 0; i < chain.edges.size(); ++i) {
                if (chain.faces[i] != sides)
                    throw std::invalid_argument("Fillet: a feature beside edge " + s.EdgeText(c.edge) + ", whose faces change along it: not built yet");
                const Edge3d &x = s.Edges()[chain.edges[i]];
                const bool isForward = x.start == chain.vertices[i];
                spine.pieces.push_back({isForward ? i : i + 1, isForward ? i + 1 : i, {PictureOf(s, sides[0], chain.edges[i]), PictureOf(s, sides[1], chain.edges[i])}});
            }
            for (const uint32_t v : chain.vertices)
                spine.points.push_back(s.Vertices()[v].point);
            return spine;
        }

        // a boss keeps the material under its footprint (the face's inner edges, in any loop); 4 r: a column's depth into
        // the material
        Shape3d Kept(const Shape3d &s, Shape3d tool, const std::array<uint32_t, 2> &sides, double r) {
            for (const uint32_t side : sides) {
                const Face3d &f = s.Faces()[side];
                Wire feet;
                for (const Wire &loop : f.Domain().Loops())
                    for (const Edge &picture : loop.Edges())
                        if (const Properties &p = PropsOf(picture); p && p->edge3d && !ssi::SideOfEdge(s, *p->edge3d).isOuter)
                            feet.Add(picture);
                if (feet.Size() == 0)
                    continue;
                const PlaneMap *plane = std::get_if<PlaneMap>(&f.Map());
                if (!plane)
                    throw std::invalid_argument("Fillet: a boss on a curved face in the band of a rounded edge: not built yet");
                bool isReversed = false;
                for (const Shell3d &h : s.Shells())
                    for (const OrientedFace &o : h.faces)
                        if (o.face == side)
                            isReversed = o.isReversed;
                const double depth = 4.0 * r;
                const AxisSystem &frame = plane->frame;
                const AxisSystem start(isReversed ? frame.Origin() : frame.Origin() - frame.Normal() * depth, frame.Normal(), frame.XDirection());
                tool = Subtract(tool, ExtrudedSolid(Face(feet), start, depth));
            }
            return tool;
        }

        ChainFillet ChainOf(const Shape3d &s, uint32_t edge, const Chain &chain, double r, const ssi::EdgeBall &at);

        // an end of several faces all turned away from the chain (the part ends there): the tool runs on beyond them, up to a plane across
        // the straight chain, r past their farthest vertex
        SurfaceMap CapBeyond(const Shape3d &s, const ChainFillet &c, const ChainFillet &fillet, const std::set<uint32_t> &there, bool isStart) {
            const uint32_t v = isStart ? c.chain.vertices.front() : c.chain.vertices.back();
            const StraightContact *line = std::get_if<StraightContact>(&fillet.lines[0]);
            bool isEnding = line && c.at.isOuter;
            for (uint32_t x = 0; x < (uint32_t)s.Edges().size(); ++x)
                if (const Edge3d &e = s.Edges()[x]; (e.start == v || e.end == v) && e.faces.size() == 2 && (there.count(e.faces[0]) || there.count(e.faces[1])))
                    isEnding = isEnding && ssi::SideOfEdge(s, x).isOuter;
            if (!isEnding)
                throw std::invalid_argument("Fillet: the band of edge " + s.EdgeText(c.edge) + " covers a face, and its end is no single face: built for a straight outer edge ending with the "
                                            "part only, for now");
            const Vector3 way = line->along * (isStart ? -1.0 : 1.0), at = s.Vertices()[v].point;
            double reach = 0.0;
            for (const Edge3d &e : s.Edges())
                if (std::any_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) { return there.count(f) != 0; }))
                    for (const uint32_t u : {e.start, e.end})
                        reach = std::max(reach, Dot(s.Vertices()[u].point - at, way));
            return PlaneMap{AxesAlong(at + way * (reach + line->reach / 8.0), way)};
        }

        // the ball rolls on as a real ball would, touching the edge's other face and the one beyond
        // the covered face
        Shape3d CoveredFilleted(const Shape3d &s, const ChainFillet &c, size_t covered, double r) {
            const Chain &chain = c.chain;
            const uint32_t a = chain.faces.front()[1 - covered], b = chain.faces.front()[covered];
            for (const std::array<uint32_t, 2> &f : chain.faces)
                if (f != chain.faces.front())
                    throw std::invalid_argument("Fillet: the band of edge " + s.EdgeText(c.edge) + " covers a face, and its faces change along it: not built yet");
            if (c.isChamfer)
                throw std::invalid_argument("Chamfer: the band of edge " + s.EdgeText(c.edge) + " covers a face: built for a fillet only, for now");
            if (c.isCurvature)
                throw std::invalid_argument("Fillet: continuity = px.Curvature: the band of edge " + s.EdgeText(c.edge) + " covers a face: not built yet (px.Tangent rounds it)");
            const bool isOuter = c.at.isOuter;
            const std::array<uint32_t, 2> ends{chain.vertices.front(), chain.vertices.back()};
            std::set<uint32_t> beyond;
            for (uint32_t x = 0; x < (uint32_t)s.Edges().size(); ++x) {
                const Edge3d &e = s.Edges()[x];
                if (e.faces.size() != 2 || (e.faces[0] != b && e.faces[1] != b) || std::find(chain.edges.begin(), chain.edges.end(), x) != chain.edges.end() ||
                    e.start == ends[0] || e.start == ends[1] || e.end == ends[0] || e.end == ends[1])
                    continue;
                beyond.insert(e.faces[0] == b ? e.faces[1] : e.faces[0]);
            }
            if (beyond.size() != 1)
                throw std::invalid_argument("Fillet: the band of edge " + s.EdgeText(c.edge) + " covers face " + std::to_string(b) + ", beyond which lies no single face: not built yet");
            const uint32_t far = *beyond.begin();
            std::vector<bool> isVoid(s.Shells().size(), false);
            for (const Solid3d &solid : s.Solids())
                for (const OrientedShell &l : solid.shells)
                    isVoid[l.shell] = l.isReversed;
            const auto sign = [&](uint32_t face) {
                for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h)
                    for (const OrientedFace &o : s.Shells()[h].faces)
                        if (o.face == face)
                            return o.isReversed != isVoid[h] ? -1.0 : 1.0;
                return 1.0;
            };
            const double towards = isOuter ? -r : r;
            const auto [onA, da] = ssi::BallSupportOf(s.Faces()[a].Map(), towards * sign(a));
            const auto [onFar, dFar] = ssi::BallSupportOf(s.Faces()[far].Map(), towards * sign(far));
            const ssi::EdgeBall at{ssi::RollingBall(onA, da, onFar, dFar), a, far, isOuter};
            const ChainFillet fillet = ChainOf(s, c.edge, chain, r, at);
            const Vector3 middle = OnCurve(s.Edges()[chain.edges[chain.edges.size() / 2]], 0.5);
            if (s.Faces()[far].Locate(std::visit([&](const auto &l) { return l.PointOpposite(middle); }, fillet.lines[1])) == Where::Outside)
                throw std::invalid_argument("Fillet: the band of edge " + s.EdgeText(c.edge) + " covers a face, and the ball would touch only the corner beyond it: not built yet");
            ChainEnds e;
            Spine spine;
            std::array<std::optional<SurfaceMap>, 2> caps;
            for (size_t k = 0; k < 2; ++k) {
                std::set<uint32_t> there;
                for (const Edge3d &x : s.Edges())
                    if (x.start == ends[k] || x.end == ends[k])
                        for (const uint32_t f : x.faces)
                            if (f != a && f != b)
                                there.insert(f);
                if (there.size() != 1)
                    caps[k] = CapBeyond(s, c, fillet, there, k == 0);
                const uint32_t ending = *there.begin();
                const SurfaceMap &wall = caps[k] ? *caps[k] : s.Faces()[ending].Map();
                for (size_t side = 0; side < 2; ++side) {
                    const std::optional<Vector3> end = std::visit([&](const auto &l) { return l.EndOn(wall, k == 0, [](const Vector3 &) { return true; }); }, fillet.lines[side]);
                    if (!end)
                        throw std::invalid_argument("Fillet: the contact line beside edge " + s.EdgeText(c.edge) + " does not end on the face at its end");
                    e.contact[k][side] = *end;
                    e.endFace[k][side] = ending;
                    e.isEnding[k][side] = true;
                }
                const std::optional<Vector3> meet = MeetingPoint(s.Faces()[a].Map(), s.Faces()[far].Map(), wall, s.Vertices()[ends[k]].point);
                if (!meet)
                    throw std::invalid_argument("Fillet: the faces round the covered face of edge " + s.EdgeText(c.edge) + " meet in no point at its end");
                spine.points.push_back(*meet);
            }
            // the line where a and the face beyond meet, a piece per edge of the chain, guided by that edge: their points at its inner vertices in
            // the plane across the chain
            for (size_t i = 1; i < chain.edges.size(); ++i) {
                const Edge3d &x = s.Edges()[chain.edges[i]];
                const Vector3 at = s.Vertices()[chain.vertices[i]].point;
                const std::optional<Vector3> meet = MeetingPoint(s.Faces()[a].Map(), s.Faces()[far].Map(), PlaneMap{AxesAlong(at, x.TangentAtFraction(x.start == chain.vertices[i] ? 0.0 : 1.0))}, at);
                if (!meet)
                    throw std::invalid_argument("Fillet: the faces round the covered face of edge " + s.EdgeText(c.edge) + " meet in no point near " + PointText(at));
                spine.points.insert(spine.points.end() - 1, *meet);
            }
            for (size_t i = 0; i < chain.edges.size(); ++i) {
                const Edge3d &x = s.Edges()[chain.edges[i]];
                const bool isForward = x.start == chain.vertices[i];
                const size_t from = isForward ? i : i + 1, to = isForward ? i + 1 : i;
                const Edge &guide = PictureOf(s, a, chain.edges[i]);
                const bool isAlong = Norm(ToXYZ(s.Faces()[a].Map(), StartOf(guide)) - s.Vertices()[x.start].point) <= Norm(ToXYZ(s.Faces()[a].Map(), EndOf(guide)) - s.Vertices()[x.start].point);
                const size_t first = isAlong ? from : to, last = isAlong ? to : from;
                std::vector<Edge> pictures;
                for (size_t side = 0; side < 2; ++side) {
                    const SurfaceMap &on = s.Faces()[side == 0 ? a : far].Map();
                    const std::optional<Edge> drawn = ssi::CutPicture(on, s.Faces()[a].Map(), s.Faces()[far].Map(), s.Faces()[a].Map(), guide, spine.points[first], spine.points[last],
                                                                      s.Faces()[side == 0 ? a : far].UVOf(ToXYZ(s.Faces()[a].Map(), ExactPointAtFraction(guide, 0.125))), ssi::fitTolerance);
                    if (!drawn)
                        throw std::invalid_argument("Fillet: the line where the faces round the covered face of edge " + s.EdgeText(c.edge) + " meet could not be drawn");
                    pictures.push_back(*drawn);
                }
                spine.pieces.push_back({first, last, {pictures[0], pictures[1]}});
            }
            const Shape3d tool = ToolOf(s, {a, far}, spine, fillet, e, FaceOf(fillet), caps);
            if ((caps[0] || caps[1]) && Intersect(s, tool).Solids().size() != 1)
                throw std::invalid_argument("Fillet: the band of edge " + s.EdgeText(c.edge) + " covers a face, and beyond its end of several faces lies more material: not built yet");
            return isOuter ? Subtract(s, tool) : Unite(s, tool);
        }

        // the side whose contact line lies off its face all along (a feature in the band leaves it off in places only): past the border of a
        // B-spline face's surface too, where the contact point reads as the border's
        std::optional<size_t> CoveredSideOf(const Shape3d &s, const ChainFillet &c) {
            for (size_t side = 0; side < 2; ++side) {
                bool isCovered = true;
                for (int k = 1; k < 8 && isCovered; ++k) {
                    const double t = (double)k / 8.0 * (double)c.chain.edges.size();
                    const size_t i = std::min(c.chain.edges.size() - 1, (size_t)t);
                    const Vector3 p = OnCurve(s.Edges()[c.chain.edges[i]], t - (double)i);
                    const Face3d &on = s.Faces()[c.chain.faces[i][side]];
                    const Vector3 x = std::visit([&](const auto &l) { return l.PointOpposite(p); }, c.lines[side]);
                    isCovered = on.Locate(x) == Where::Outside || Norm(on.PointAt(on.UVOf(x)) - x) > ssi::fitTolerance;
                }
                if (isCovered)
                    return side;
            }
            return std::nullopt;
        }

        // a B-spline face's box is its whole surface's: here one about its own domain, in 8 by 8 cells, each about its middle by half its
        // diagonal (the picture's scales let nothing stretch)
        BBox3 BoxAround(const Face3d &f) {
            if (!std::holds_alternative<BSplineMap>(f.Map()) && !std::holds_alternative<OffsetMap>(f.Map()))
                return f.Box();
            const BBox domain = f.Domain().Box();
            const Vertex size = domain.Size() * 0.125;
            const double half = 0.5 * Norm(size);
            BBox3 out;
            for (int i = 0; i < 8; ++i)
                for (int j = 0; j < 8; ++j)
                    out.Grow(f.PointAt({domain.x0 + size.x * ((double)i + 0.5), domain.y0 + size.y * ((double)j + 0.5)}));
            out.lo = out.lo - Vector3{half, half, half};
            out.hi = out.hi + Vector3{half, half, half};
            return out;
        }

        // the end face takes the cap by the outlines' symmetric difference: one rule loses its corner at an outer corner
        // and gains what the fillet uncovers at a wall. A corner's sphere: its frame's x towards the vertex, so that the
        // piece lies about its equator. A made contact edge belongs to the chain whose fillet surface lies nearest its
        // middle
        Shape3d FilletedChains(const Shape3d &s, const std::vector<ChainFillet> &chains, double r, const std::set<uint32_t> &joints, const Setbacks &setbacks) {
            const size_t m = chains.size();
            std::map<uint32_t, std::vector<std::pair<size_t, size_t>>> endsAt;
            for (size_t j = 0; j < m; ++j)
                for (size_t k = 0; k < 2; ++k)
                    endsAt[k == 0 ? chains[j].chain.vertices.front() : chains[j].chain.vertices.back()].push_back({j, k});
            const std::map<uint32_t, Mitre> mitres = MitresOf(s, chains, r, joints, endsAt);
            const std::map<uint32_t, Corner> cornerAt = CornersOf(s, chains, r, joints, setbacks, endsAt, mitres);
            std::vector<ChainEnds> ends(m);
            std::set<uint32_t> atEnds;
            for (size_t j = 0; j < m; ++j)
                for (size_t k = 0; k < 2; ++k) {
                    const uint32_t edge = chains[j].edge;
                    const std::array<std::array<uint32_t, 2>, 2> sides{chains[j].chain.faces.front(), chains[j].chain.faces.back()};
                    const std::array<uint32_t, 2> corners{chains[j].chain.vertices.front(), chains[j].chain.vertices.back()},
                        endEdges{chains[j].chain.edges.front(), chains[j].chain.edges.back()};
                    if (const auto c = cornerAt.find(corners[k]); c != cornerAt.end()) {
                        const Vector3 stop = c->second.StopOf(2 * j + k);
                        for (size_t side = 0; side < 2; ++side)
                            ends[j].contact[k][side] = !c->second.stops.count(2 * j + k) ? c->second.touch.at(sides[k][side])
                                                       : side == 0                        ? chains[j].at.ball.OnA(stop)
                                                                                          : chains[j].at.ball.OnB(stop);
                        continue;
                    }
                    if (const auto mitre = mitres.find(corners[k]); mitre != mitres.end()) {
                        for (size_t side = 0; side < 2; ++side)
                            ends[j].contact[k][side] = mitre->second.ContactOf(j, sides[k][side]);
                        continue;
                    }
                    if (joints.count(corners[k])) {
                        for (size_t side = 0; side < 2; ++side)
                            ends[j].contact[k][side] = std::visit([&](const auto &line) { return line.PointOpposite(s.Vertices()[corners[k]].point); }, chains[j].lines[side]);
                        continue;
                    }
                    const Vector3 corner = s.Vertices()[corners[k]].point;
                    for (size_t side = 0; side < 2; ++side) {
                        const uint32_t on = sides[k][side];
                        uint32_t at = corners[k], from = endEdges[k];
                        for (size_t step = 0;; ++step) {
                            std::optional<uint32_t> next;
                            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e) {
                                const Edge3d &x = s.Edges()[e];
                                if (e != from && (x.start == at || x.end == at) && x.faces.size() == 2 && (x.faces[0] == on || x.faces[1] == on))
                                    next = e;
                            }
                            if (!next || step == s.Edges().size())
                                throw std::invalid_argument("Fillet: the contact line of edge " + s.EdgeText(edge) + " meets no face at the edge's end near " + PointText(corner));
                            const Edge3d &e = s.Edges()[*next];
                            const uint32_t across = e.faces[0] == on ? e.faces[1] : e.faces[0], far = e.start == at ? e.end : e.start;
                            atEnds.insert(across);
                            const SurfaceMap &ending = s.Faces()[across].Map();
                            // a contact line that ends on the very border of a B-spline end face: its surface a tenth of the radius longer there
                            const SurfaceMap wall = ssi::IsParametric(ending) && !std::holds_alternative<NormalSweepMap>(ending)
                                                        ? ssi::BallSupportOf(ending, 0.0, {{s.Vertices()[at].point, 0.1 * r}}).first
                                                        : ending;
                            // an end face running smoothly into one of the edge's faces (a neighbouring fillet): its surface beyond
                            // its own border is no wall to stop at
                            const bool isSmooth = IsTouchAt(ending, s.Faces()[sides[k][0]].Map(), corner) || IsTouchAt(ending, s.Faces()[sides[k][1]].Map(), corner);
                            const auto isAccepted = [&](const Vector3 &p) { return !isSmooth || s.Faces()[across].Locate(p) != Where::Outside; };
                            const bool isSeam = IsTouchAt(ending, s.Faces()[on].Map(), s.Vertices()[at].point);
                            const Vector3 inside = OnCurve(s.Edges()[endEdges[k]], s.Edges()[endEdges[k]].start == corners[k] ? 1.0 / 8.0 : 7.0 / 8.0);
                            const std::optional<Vector3> end = !isSeam && std::holds_alternative<NormalSweepMap>(ending)
                                                                   ? EndOnSide(chains[j].lines[side], ending, k == 0, 0.1 * r, isAccepted)
                                                               : !isSeam && std::holds_alternative<RollingBallMap>(ending)
                                                                   ? EndOnFillet(chains[j].lines[side], *std::get<RollingBallMap>(ending).surface, k == 0,
                                                                                 std::visit([&](const auto &l) { return l.PointOpposite(inside); }, chains[j].lines[side]),
                                                                                 Norm(corner - inside) + 8.0 * r, [](const Vector3 &) { return true; })
                                                                   : std::visit([&](const auto &line) {
                                                                         return isSeam ? SeamCrossing(s, on, *next, line, inside, corner * 2.0 - inside)
                                                                                       : line.EndOn(wall, k == 0, isAccepted);
                                                                     }, chains[j].lines[side]);
                            if (!end) {
                                if (!isSmooth)
                                    throw std::invalid_argument("Fillet: the contact line of edge " + s.EdgeText(edge) + " does not end on the face at the edge's end near " +
                                                                PointText(corner) + " (the fillet would run past that face)");
                                from = *next;
                                at = far;
                                continue;
                            }
                            const Along along = WhereAlong(s, on, *next, at, *end);
                            const bool isPastStart = along != Along::Before, isOnEdge = along == Along::On;
                            const bool isInside = along == Along::Before && s.Faces()[on].Locate(*end) == Where::Inside;
                            if (isOnEdge || (isInside && step == 0)) {
                                for (const Edge3d &x : s.Edges())
                                    if (x.start == at || x.end == at || x.start == far || x.end == far)
                                        atEnds.insert(x.faces.begin(), x.faces.end());
                                ends[j].contact[k][side] = *end;
                                ends[j].endFace[k][side] = across;
                                ends[j].isEnding[k][side] = isOnEdge;
                                ends[j].isBeyond[k][side] = step > 0;
                                ends[j].isOnSeam[k][side] = isSeam;
                                break;
                            }
                            if (!isPastStart || isInside)
                                throw std::invalid_argument("Fillet: the contact line of edge " + s.EdgeText(edge) + " leaves face " + std::to_string(on) + " at " + PointText(*end) +
                                                            " before the end near " + PointText(corner));
                            from = *next;
                            at = far;
                        }
                    }
                }
            for (const uint32_t v : joints) {
                const std::vector<std::pair<size_t, size_t>> &list = endsAt.at(v);
                if (list.size() != 2)
                    throw std::invalid_argument("Fillet: the tangent chain at " + PointText(s.Vertices()[v].point) + " meets other rounded edges there: not built yet");
                // a side or fillet face is rolled on by its copy, within supportFit of it: that moves the ball's centre and with it the contact point by
                // up to twice the fit, on each of the two chains: 4 supportFit, 4e-8 of the 1e-7 a shape's check allows
                const auto isCopied = [&](const std::pair<size_t, size_t> &end) {
                    const std::array<uint32_t, 2> &sides = end.second == 0 ? chains[end.first].chain.faces.front() : chains[end.first].chain.faces.back();
                    return std::any_of(sides.begin(), sides.end(), [&](uint32_t f) {
                        return std::holds_alternative<NormalSweepMap>(s.Faces()[f].Map()) || std::holds_alternative<RollingBallMap>(s.Faces()[f].Map());
                    });
                };
                const double fit = isCopied(list[0]) || isCopied(list[1]) ? 4.0 * supportFit : 0.0;
                for (const Vector3 &p : ends[list[0].first].contact[list[0].second]) {
                    std::array<Vector3, 2> &other = ends[list[1].first].contact[list[1].second];
                    const double rounding = std::max(fit, ssi::PointRounding(Norm(p)));
                    if (Vector3 &nearest = Norm(p - other[0]) <= Norm(p - other[1]) ? other[0] : other[1]; Norm(p - nearest) <= rounding) {
                        if (fit > 0.0)
                            nearest = p;
                    } else
                        throw std::invalid_argument("Fillet: the faces along the tangent chain change away from its vertex at " + PointText(s.Vertices()[v].point) + ": not built yet");
                }
            }
            std::vector<SurfaceMap> fillets;
            for (const ChainFillet &c : chains)
                fillets.push_back(FaceOf(c));
            for (size_t j = 0; j < m; ++j)
                for (size_t side = 0; side < 2 && !chains[j].fixed; ++side)
                    if (!(chains[j].surface->UVOf(ends[j].contact[0][side]).x < chains[j].surface->UVOf(ends[j].contact[1][side]).x))
                        throw std::invalid_argument("Fillet: the fillet face's two end cuts cross each other (edge " + s.EdgeText(chains[j].edge) + ")");
            // near: what stands in the band
            const auto byTool = [&](const std::string &near) {
                if (!setbacks.empty())
                    throw std::invalid_argument("Fillet: size " + NumberText(r) + ": a feature in a rounded edge's band, with setbacks: not built yet");
                Shape3d result = s;
                for (size_t j = 0; j < m; ++j) try {
                    if (!chains[j].at.isOuter)
                        throw std::invalid_argument("Fillet: size " + NumberText(r) + ": a feature in the band of inner edge " + s.EdgeText(chains[j].edge) + " (" + near + "): not built yet");
                    result = Subtract(result, Kept(s, ToolOf(s, chains[j].chain.faces.front(), SpineOf(s, chains[j]), chains[j], ends[j], fillets[j]), chains[j].chain.faces.front(), r));
                } catch (const std::invalid_argument &x) {
                    const std::string message = x.what();
                    throw std::invalid_argument(message.starts_with("Fillet: ") ? message : "Fillet: size " + NumberText(r) + ": a feature in the band of edge " + s.EdgeText(chains[j].edge) +
                                                                                                " (" + near + ") could not be cut: " + message);
                }
                return result;
            };
            // a conservative test; any other face whose box overlaps the band's may stand in the band (a hole, a
            // boss, a cavity under it)
            std::set<uint32_t> own = atEnds;
            for (const ChainFillet &c : chains) {
                for (const std::array<uint32_t, 2> &f : c.chain.faces)
                    own.insert(f.begin(), f.end());
                for (const uint32_t v : {c.chain.vertices.front(), c.chain.vertices.back()})
                    for (const Edge3d &x : s.Edges())
                        if (x.start == v || x.end == v)
                            own.insert(x.faces.begin(), x.faces.end());
            }
            for (size_t j = 0; j < m; ++j) {
                BBox3 box;
                for (const uint32_t edge : chains[j].chain.edges)
                    for (int k = 0; k <= 16; ++k) {
                        const Vector3 p = OnCurve(s.Edges()[edge], (double)k / 16.0);
                        box.Grow(p);
                        if (chains[j].fixed)
                            for (const ContactLine &line : chains[j].lines)
                                box.Grow(std::visit([&](const auto &l) { return l.PointOpposite(p); }, line));
                    }
                double reach = 0.0;
                for (size_t k = 0; k < 2; ++k)
                    for (size_t side = 0; side < 2; ++side) {
                        const Vector3 vertex = s.Vertices()[k == 0 ? chains[j].chain.vertices.front() : chains[j].chain.vertices.back()].point;
                        reach = std::max(reach, Norm(ends[j].contact[k][side] - vertex));
                        box.Grow(ends[j].contact[k][side]);
                    }
                // the strips bulge off the chords on a curved face, and a general fillet's contact lines are known at the ends
                // only: a quarter of the reach on the plain kinds, the whole of it on the general one
                for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
                    if (!own.count(f) && BoxAround(s.Faces()[f]).Overlaps(box, (chains[j].fixed ? 0.25 : 1.0) * reach))
                        return byTool("face " + std::to_string(f));
            }
            std::map<uint32_t, SetbackRing> ringAt;
            for (const auto &[v, corner] : cornerAt)
                if (!corner.stops.empty())
                    ringAt.emplace(v, SetbackRingOf(s, chains, ends, endsAt.at(v), v, corner, r));
            std::vector<FaceCurve> drawn;
            // two fillets consuming the face between them meet on one contact line: drawn once, so that it is one edge of both
            // fillet faces
            std::vector<std::array<Vector3, 3>> drawnOn;
            std::vector<uint32_t> drawnFace;
            const auto isDrawn = [&](uint32_t face, const Vector3 &a, const Vector3 &b, const Vector3 &middle) {
                const auto same = [&](const Vector3 &p, const Vector3 &q) { return Norm(p - q) <= ssi::PointRounding(Norm(p)); };
                for (size_t i = 0; i < drawnOn.size(); ++i)
                    if (drawnFace[i] == face && same(middle, drawnOn[i][2]) &&
                        ((same(a, drawnOn[i][0]) && same(b, drawnOn[i][1])) || (same(a, drawnOn[i][1]) && same(b, drawnOn[i][0]))))
                        return true;
                drawnOn.push_back({a, b, middle});
                drawnFace.push_back(face);
                return false;
            };
            for (size_t j = 0; j < m; ++j) {
                const Chain &chain = chains[j].chain;
                const size_t n = chain.edges.size();
                const std::array<uint32_t, 2> corners{chain.vertices.front(), chain.vertices.back()};
                const std::array<std::array<uint32_t, 2>, 2> sides{chain.faces.front(), chain.faces.back()};
                for (size_t side = 0; side < 2; ++side) {
                    const ContactLine &line = chains[j].lines[side];
                    for (size_t i = 0; i < n; ++i) {
                        const uint32_t on = chain.faces[i][side];
                        const auto opposite = [&](uint32_t v) { return std::visit([&](const auto &l) { return l.PointOpposite(s.Vertices()[v].point); }, line); };
                        const Vector3 from = i == 0 ? ends[j].contact[0][side] : opposite(chain.vertices[i]);
                        const Vector3 to = i + 1 == n ? ends[j].contact[1][side] : opposite(chain.vertices[i + 1]);
                        if (isDrawn(on, from, to, std::visit([&](const auto &l) { return l.PointOpposite(OnCurve(s.Edges()[chain.edges[i]], 0.5)); }, line)))
                            continue;
                        const std::optional<Edge> picture = std::visit([&](const auto &l) { return l.PictureOn(s.Faces()[on], from, to); }, line);
                        if (!picture)
                            throw std::invalid_argument("Fillet: the contact line on face " + std::to_string(on) + " could not be drawn (edge " + s.EdgeText(chains[j].edge) + ")");
                        for (const Edge &piece : OverSeams(s.Faces()[on], *picture))
                            drawn.push_back({on, piece, FaceCurve::Kind::Drawn});
                    }
                    for (size_t k = 0; k < 2; ++k)
                        if (ends[j].endFace[k][side] && !ends[j].isEnding[k][side]) {
                            const Face3d &f = s.Faces()[sides[k][side]];
                            const Vector3 corner = s.Vertices()[corners[k]].point, &contact = ends[j].contact[k][side];
                            const std::optional<Edge> closing = ssi::CutPicture(f.Map(), f.Map(), s.Faces()[*ends[j].endFace[k][side]].Map(), f.Map(),
                                                                                Line(f.UVOf(corner), f.UVOf(contact)), corner, contact,
                                                                                f.UVOf(corner * 0.875 + contact * 0.125), ssi::fitTolerance);
                            if (!closing)
                                throw std::invalid_argument("Fillet: the end of the strip on face " + std::to_string(sides[k][side]) + " could not be drawn (edge " +
                                                            std::to_string(chains[j].edge) + ")");
                            for (const Edge &piece : OverSeams(f, *closing))
                                drawn.push_back({sides[k][side], piece, FaceCurve::Kind::Drawn});
                        }
                }
            }
            for (const auto &[v, ring] : ringAt)
                for (size_t i = 0; i < ring.border.size(); ++i)
                    if (!ring.border[i].isArc)
                        for (const Edge &half : ConicHalvesOn(s.Faces()[ring.of[i]], ring.border[i]))
                            drawn.push_back({(uint32_t)ring.of[i], half, FaceCurve::Kind::Drawn});
            for (const auto &[v, mitre] : mitres)
                if (!mitre.isEven && !mitre.isPast) {
                    const Face3d &f = s.Faces()[mitre.own[0]];
                    const std::optional<Edge> cutOff = ssi::CutPicture(f.Map(), f.Map(), fillets[mitre.ends[1].first], f.Map(), Line(f.UVOf(mitre.m), f.UVOf(mitre.t)), mitre.m, mitre.t,
                                                                       f.UVOf(mitre.m * 0.875 + mitre.t * 0.125), ssi::fitTolerance);
                    if (!cutOff)
                        throw std::invalid_argument("Fillet: the fillet's cut with face " + std::to_string(mitre.own[0]) + " could not be drawn near " + PointText(mitre.t));
                    drawn.push_back({mitre.own[0], *cutOff, FaceCurve::Kind::Drawn});
                }
            Shape3d cut = s;
            const std::vector<uint32_t> made = cut.Imprint(drawn);
            // a mitre's vertices: q, m (p where isPast) and t
            std::map<uint32_t, std::array<uint32_t, 3>> mitreAt;
            for (const auto &[v, mitre] : mitres)
                mitreAt.emplace(v, std::array{NearestVertex(cut, mitre.q), NearestVertex(cut, mitre.isPast ? mitre.p : mitre.m), NearestVertex(cut, mitre.t)});
            std::set<uint32_t> conicMiddles;
            for (const auto &[v, ring] : ringAt)
                for (size_t i = 0; i < ring.border.size(); ++i)
                    if (!ring.border[i].isArc)
                        conicMiddles.insert(NearestVertex(cut, ring.border[i].PointAt(0.5)));
            std::vector<uint32_t> kept, keptBy, endVertices;
            for (const ChainFillet &c : chains) {
                for (size_t i = 0; i < c.chain.edges.size(); ++i) {
                    const std::optional<uint32_t> p = VertexAt(cut, s.Vertices()[c.chain.vertices[i]].point), q = VertexAt(cut, s.Vertices()[c.chain.vertices[i + 1]].point);
                    std::optional<uint32_t> found;
                    for (uint32_t e = 0; e < (uint32_t)cut.Edges().size() && p && q; ++e) {
                        const Edge3d &x = cut.Edges()[e];
                        // of several between the two vertices the one that runs where the edge does
                        const Vector3 middle = OnCurve(s.Edges()[c.chain.edges[i]], 0.5);
                        if (x.faces.size() == 2 && ((x.start == *p && x.end == *q) || (x.start == *q && x.end == *p)) &&
                            (!found || Norm(OnCurve(x, 0.5) - middle) < Norm(OnCurve(cut.Edges()[*found], 0.5) - middle)))
                            found = e;
                    }
                    if (!found)
                        throw std::invalid_argument("Fillet: edge " + s.EdgeText(c.chain.edges[i]) + " was lost in the imprint of its contact lines");
                    kept.push_back(*found);
                    keptBy.push_back((uint32_t)(&c - chains.data()));
                }
                for (const uint32_t v : {c.chain.vertices.front(), c.chain.vertices.back()})
                    if (!cornerAt.count(v) && !joints.count(v) && !mitres.count(v))
                        endVertices.push_back(*VertexAt(cut, s.Vertices()[v].point));
            }
            // a face holding edges of two chains (a corner's) is no chain's strip
            std::vector<std::optional<uint32_t>> stripOf(cut.Faces().size());
            std::vector<bool> isShared(cut.Faces().size(), false);
            std::vector<std::set<size_t>> chainsOn(cut.Faces().size());
            for (size_t i = 0; i < kept.size(); ++i)
                for (const uint32_t f : cut.Edges()[kept[i]].faces) {
                    if (stripOf[f] && *stripOf[f] != keptBy[i])
                        isShared[f] = true;
                    stripOf[f] = keptBy[i];
                    chainsOn[f].insert(keptBy[i]);
                }
            std::vector<bool> isDropped(cut.Faces().size(), false);
            for (const uint32_t e : kept)
                for (const uint32_t f : cut.Edges()[e].faces)
                    isDropped[f] = true;
            std::vector<uint32_t> index(cut.Faces().size(), 0);
            uint32_t face = 0;
            for (uint32_t f = 0; f < (uint32_t)cut.Faces().size(); ++f)
                index[f] = isDropped[f] ? 0 : face++;
            Shape3dBuilder builder(cut, "Fillet", isDropped, cut.Sources(0));
            std::vector<std::vector<Shape3dBuilder::Picture>> pictures(m);
            const auto isOfStrip = [&](const Edge3d &e) { return std::any_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) { return isDropped[f]; }); };
            std::vector<size_t> contacts(m, 0);
            for (const uint32_t me : made) {
                const Edge3d &e = cut.Edges()[me];
                if (std::any_of(endVertices.begin(), endVertices.end(), [&](uint32_t v) { return e.start == v || e.end == v; }) || !isOfStrip(e) ||
                    conicMiddles.count(e.start) || conicMiddles.count(e.end))
                    continue;
                if (const auto cutOff = std::find_if(mitreAt.begin(), mitreAt.end(), [&](const auto &x) {
                        return !mitres.at(x.first).isEven && !mitres.at(x.first).isPast && ((e.start == x.second[1] && e.end == x.second[2]) || (e.start == x.second[2] && e.end == x.second[1]));
                    }); cutOff != mitreAt.end()) {
                    const Mitre &mitre = mitres.at(cutOff->first);
                    const size_t j = mitre.ends[1].first;
                    const SurfaceMap &wall = s.Faces()[mitre.own[0]].Map();
                    const Vector3 &from = cut.Vertices()[e.start].point, &to = cut.Vertices()[e.end].point;
                    const Vertex a = s.Faces()[mitre.own[0]].UVOf(from), b = s.Faces()[mitre.own[0]].UVOf(to);
                    const std::optional<Edge> onFillet = ssi::CutPicture(fillets[j], wall, fillets[j], wall, Line(a, b), from, to,
                                                                         NearestCopy(fillets[j], ToXYZ(wall, a * 0.875 + b * 0.125), chains[j].middle), ssi::fitTolerance);
                    if (!onFillet)
                        throw std::invalid_argument("Fillet: the fillet's cut with face " + std::to_string(mitre.own[0]) + " could not be drawn near " + PointText(mitre.t));
                    pictures[j].push_back({*onFillet, me, e.start, e.end});
                    continue;
                }
                std::vector<size_t> owners;
                for (const uint32_t f : e.faces)
                    if (isDropped[f] && stripOf[f] && !isShared[f] && std::find(owners.begin(), owners.end(), (size_t)*stripOf[f]) == owners.end())
                        owners.push_back(*stripOf[f]);
                if (owners.empty() && m == 1)
                    owners.push_back(0);
                if (owners.empty()) {
                    const Vector3 middle = OnCurve(e, 0.5);
                    const double rounding = ssi::PointRounding(Norm(middle));
                    // of the chains along the strip f the one whose fillet surface lies nearest the middle; of chains on one surface
                    // (edges in one line) the one whose contact lines lie nearest
                    const auto ownerOn = [&](uint32_t f) {
                        std::optional<size_t> owner;
                        double least = std::numeric_limits<double>::infinity(), leastAlong = least;
                        for (const size_t j : chainsOn[f]) {
                            const ssi::Implicit g = ssi::EquationNear(fillets[j], middle);
                            const double off = std::abs(g.value) / Norm(g.gradient);
                            double along = std::numeric_limits<double>::infinity();
                            for (const uint32_t edge : chains[j].chain.edges)
                                for (const ContactLine &line : chains[j].lines)
                                    along = std::min(along, Norm(std::visit([&](const auto &l) { return l.PointOpposite(OnCurve(s.Edges()[edge], 0.5)); }, line) - middle));
                            if (off < least - rounding || (off <= least + rounding && along < leastAlong)) {
                                least = off;
                                leastAlong = along;
                                owner = j;
                            }
                        }
                        return std::pair{owner, least};
                    };
                    const bool isBetween = isDropped[e.faces[0]] && isDropped[e.faces[1]];
                    // a contact line between two strips is both fillet faces' edge: each lies on it by construction, to rounding
                    for (const uint32_t f : e.faces)
                        if (isDropped[f])
                            if (const auto [owner, off] = ownerOn(f); owner && (!isBetween || off <= rounding) && std::find(owners.begin(), owners.end(), *owner) == owners.end())
                                owners.push_back(*owner);
                    if (isBetween && owners.size() != 2)
                        throw std::invalid_argument("Fillet: size " + NumberText(r) + ": rounded edges' bands meet on a face near " + PointText(middle) +
                                                    " without two fillet faces meeting there: not built yet");
                }
                // the builder keeps only the kept faces' edges: an edge between two strips needs one of its own
                const uint32_t link = isDropped[e.faces[0]] && isDropped[e.faces[1]] ? builder.AddEdge(e.start, e.end, face + (uint32_t)owners.front()) : me;
                for (const size_t owner : owners) {
                    const auto onFillet = [&](const Vector3 &p) { return NearestCopy(fillets[owner], p, chains[owner].middle); };
                    const Vertex from = onFillet(cut.Vertices()[e.start].point), to = onFillet(cut.Vertices()[e.end].point);
                    // on a cone a circle about its axis is an arc about the tip in its sector: the way round through the edge's
                    // middle
                    if (std::holds_alternative<ConeMap>(fillets[owner]))
                        pictures[owner].push_back({Arc(from, to, Vertex{}, Cross(from, onFillet(OnCurve(e, 0.5))) > 0.0), link, e.start, e.end});
                    else
                        pictures[owner].push_back({Line(from, to), link, e.start, e.end});
                    ++contacts[owner];
                }
            }
            for (size_t j = 0; j < m; ++j)
                if (contacts[j] < 2)
                    throw std::invalid_argument("Fillet: the contact lines did not cut the two faces of edge " + s.EdgeText(chains[j].edge) + " as two strips");
            std::vector<bool> isKept(cut.Edges().size(), false), isMade(cut.Edges().size(), false);
            for (const uint32_t e : kept)
                isKept[e] = true;
            for (const uint32_t e : made)
                isMade[e] = true;
            const auto isBorderOfStrip = [&](uint32_t e) {
                const Edge3d &x = cut.Edges()[e];
                return !isKept[e] && !isMade[e] && x.faces.size() == 2 && isDropped[x.faces[0]] != isDropped[x.faces[1]];
            };
            const auto keptFaceOf = [&](uint32_t e) { return isDropped[cut.Edges()[e].faces[0]] ? cut.Edges()[e].faces[1] : cut.Edges()[e].faces[0]; };
            const auto otherFace = [&](uint32_t e, uint32_t f) { return cut.Edges()[e].faces[0] == f ? cut.Edges()[e].faces[1] : cut.Edges()[e].faces[0]; };
            const auto farEnd = [&](uint32_t e, uint32_t v) { return cut.Edges()[e].start == v ? cut.Edges()[e].end : cut.Edges()[e].start; };
            const auto pointOf = [&](uint32_t v) { return cut.Vertices()[v].point; };
            const auto edgeAt = [&](uint32_t v, const auto &isWanted) {
                std::optional<uint32_t> found;
                for (uint32_t e = 0; e < (uint32_t)cut.Edges().size(); ++e)
                    if ((cut.Edges()[e].start == v || cut.Edges()[e].end == v) && isWanted(e))
                        found = e;
                return found;
            };
            std::vector<bool> isCapped(cut.Edges().size(), false);
            for (uint32_t e = 0; e < (uint32_t)cut.Edges().size(); ++e)
                if (isBorderOfStrip(e))
                    builder.TakeOut(e);
            for (size_t j = 0; j < m; ++j)
                for (size_t k = 0; k < 2; ++k) {
                    if (!ends[j].endFace[k][0])
                        continue;
                    const uint32_t corner = *VertexAt(cut, s.Vertices()[k == 0 ? chains[j].chain.vertices.front() : chains[j].chain.vertices.back()].point);
                    const std::string where = " at the end of edge " + s.EdgeText(chains[j].edge) + " near " + PointText(pointOf(corner));
                    const SurfaceMap &fillet = fillets[j];
                    const auto onFillet = [&](const Vector3 &p) { return NearestCopy(fillet, p, chains[j].middle); };
                    std::array<uint32_t, 2> contactAt{}, entry{};
                    std::array<std::vector<uint32_t>, 2> path, joints;
                    for (size_t side = 0; side < 2; ++side) {
                        contactAt[side] = NearestVertex(cut, ends[j].contact[k][side]);
                        if (contactAt[side] == corner)
                            throw std::invalid_argument("Fillet: a contact line ends at the vertex itself" + where + ": not built yet");
                        if (!ends[j].isEnding[k][side]) {
                            const std::optional<uint32_t> closing = edgeAt(corner, [&](uint32_t e) { return isMade[e] && farEnd(e, corner) == contactAt[side]; });
                            if (!closing)
                                throw std::invalid_argument("Fillet: the end of a strip could not be found" + where);
                            entry[side] = *closing;
                            continue;
                        }
                        for (uint32_t at = contactAt[side], previous = (uint32_t)cut.Edges().size(); at != corner;) {
                            const std::optional<uint32_t> piece = edgeAt(at, [&](uint32_t e) {
                                if (e == previous || !isBorderOfStrip(e))
                                    return false;
                                const uint32_t dropped = isDropped[cut.Edges()[e].faces[0]] ? cut.Edges()[e].faces[0] : cut.Edges()[e].faces[1];
                                return isShared[dropped] || stripOf[dropped] == (uint32_t)j;
                            });
                            if (!piece || path[side].size() == cut.Edges().size())
                                throw std::invalid_argument("Fillet: size " + NumberText(r) + ": a strip does not close" + where +
                                                            ": its band may overlap another rounded edge's on a face, the size too large for the face between them");
                            isCapped[*piece] = true;
                            path[side].push_back(keptFaceOf(*piece));
                            at = farEnd(*piece, at);
                            if (at != corner)
                                joints[side].push_back(at);
                            previous = entry[side] = *piece;
                        }
                    }
                    const auto aroundAt = [&](uint32_t face, uint32_t from) {
                        return edgeAt(corner, [&](uint32_t e) {
                            const Edge3d &x = cut.Edges()[e];
                            return e != from && x.faces.size() == 2 && (x.faces[0] == face || x.faces[1] == face);
                        });
                    };
                    uint32_t face = keptFaceOf(entry[0]), through = entry[0];
                    if (!ends[j].isEnding[k][0]) {
                        const std::optional<uint32_t> e = aroundAt(face, through);
                        if (!e)
                            throw std::invalid_argument("Fillet: the faces around the vertex could not be followed" + where);
                        face = otherFace(*e, face);
                        through = *e;
                    }
                    const std::optional<uint32_t> restOfSecond = ends[j].isEnding[k][1] ? std::nullopt : std::optional<uint32_t>(keptFaceOf(entry[1]));
                    std::vector<uint32_t> fan;
                    for (;;) {
                        fan.push_back(face);
                        const std::optional<uint32_t> e = aroundAt(face, through);
                        if (!e || fan.size() > cut.Faces().size())
                            throw std::invalid_argument("Fillet: the faces around the vertex could not be followed" + where);
                        if (*e == entry[1] || (restOfSecond && otherFace(*e, face) == *restOfSecond))
                            break;
                        face = otherFace(*e, face);
                        through = *e;
                        if (isDropped[face])
                            throw std::invalid_argument("Fillet: the faces around the vertex could not be followed" + where);
                    }
                    std::vector<uint32_t> faces = path[0];
                    if ((!path[0].empty() && path[0].back() != fan.front()) || (!path[1].empty() && path[1].back() != fan.back()))
                        throw std::invalid_argument("Fillet: the faces around the vertex could not be followed" + where);
                    faces.insert(faces.end(), fan.begin() + (path[0].empty() ? 0 : 1), fan.end());
                    if (!path[1].empty())
                        faces.insert(faces.end(), path[1].rbegin() + 1, path[1].rend());
                    std::vector<uint32_t> junctions{corner};
                    for (const std::vector<uint32_t> &w : joints)
                        junctions.insert(junctions.end(), w.begin(), w.end());
                    std::vector<uint32_t> at{contactAt[0]};
                    std::vector<Vector3> atPoint{pointOf(contactAt[0])};
                    for (size_t i = 0; i + 1 < faces.size(); ++i) {
                        std::optional<uint32_t> between, from;
                        for (const uint32_t u : junctions)
                            if (const std::optional<uint32_t> e = edgeAt(u, [&](uint32_t e) {
                                    const Edge3d &x = cut.Edges()[e];
                                    return x.faces.size() == 2 && ((x.faces[0] == faces[i] && x.faces[1] == faces[i + 1]) || (x.faces[1] == faces[i] && x.faces[0] == faces[i + 1]));
                                })) {
                                between = e;
                                from = u;
                            }
                        if (!between)
                            throw std::invalid_argument("Fillet: two faces" + where + " meet at no edge there");
                        const Face3d &f0 = cut.Faces()[faces[i]], &f1 = cut.Faces()[faces[i + 1]];
                        const Vector3 pu = pointOf(*from);
                        const std::optional<Vector3> x = IsTouchAt(f0.Map(), f1.Map(), pu) ? RootAlong(cut, *between, *from, fillet) : MeetingPoint(fillet, f0.Map(), f1.Map(), pu);
                        if (!x)
                            throw std::invalid_argument("Fillet: the fillet face does not cross the edge between two faces" + where);
                        const Along along = WhereAlong(cut, faces[i], *between, *from, *x);
                        if (along == Along::Beyond)
                            throw std::invalid_argument("Fillet: the fillet face crosses the edge between two faces" + where + " beyond that edge's end: not built yet");
                        const bool isOn = along == Along::On;
                        uint32_t v = 0;
                        if (isOn) {
                            v = builder.SplitEdge(*between, *x);
                            const std::optional<uint32_t> piece = builder.EdgeBetween(*from, v);
                            if (!piece)
                                throw std::invalid_argument("Fillet: the edge between two faces" + where + " could not be split");
                            builder.TakeOut(*piece);
                        } else {
                            v = builder.AddVertex(*x);
                            const uint32_t piece = builder.AddEdge(*from, v, index[faces[i]]);
                            for (const uint32_t f : {faces[i], faces[i + 1]}) {
                                const Face3d &on = cut.Faces()[f];
                                const std::optional<Edge> drawn = ssi::CutPicture(on.Map(), f0.Map(), f1.Map(), on.Map(), Line(on.UVOf(pu), on.UVOf(*x)), pu, *x,
                                                                                  on.UVOf(pu * 0.875 + *x * 0.125), ssi::fitTolerance);
                                if (!drawn)
                                    throw std::invalid_argument("Fillet: the edge between two faces" + where + " could not be drawn on to the fillet");
                                builder.AddPicture(index[f], {*drawn, piece, *from, v});
                            }
                        }
                        at.push_back(v);
                        atPoint.push_back(*x);
                    }
                    at.push_back(contactAt[1]);
                    atPoint.push_back(pointOf(contactAt[1]));
                    for (size_t i = 0; i < faces.size(); ++i) {
                        const Face3d &endOn = cut.Faces()[faces[i]];
                        const Vector3 &from = atPoint[i], &to = atPoint[i + 1];
                        const Edge chord = Line(endOn.UVOf(from), endOn.UVOf(to));
                        // an end on the seam of a neighbouring fillet: both touch the face beside them there
                        const std::array<bool, 2> isTouch{(i == 0 && ends[j].isOnSeam[k][0]) || IsTouchAt(fillet, endOn.Map(), from),
                                                          (i + 1 == faces.size() && ends[j].isOnSeam[k][1]) || IsTouchAt(fillet, endOn.Map(), to)};
                        const std::optional<Edge> onEnd = ssi::CutPicture(endOn.Map(), fillet, endOn.Map(), endOn.Map(), chord, from, to, endOn.UVOf(from * 0.875 + to * 0.125),
                                                                          ssi::fitTolerance, isTouch);
                        const std::optional<Edge> onFace = ssi::CutPicture(fillet, fillet, endOn.Map(), endOn.Map(), chord, from, to, onFillet(from * 0.875 + to * 0.125),
                                                                           ssi::fitTolerance, isTouch);
                        if (!onEnd || !onFace)
                            throw std::invalid_argument("Fillet: the fillet face's cut with a face" + where + " could not be drawn");
                        const uint32_t arc = builder.AddEdge(at[i], at[i + 1], index[faces[i]]);
                        builder.AddPicture(index[faces[i]], {*onEnd, arc, at[i], at[i + 1]});
                        pictures[j].push_back({*onFace, arc, at[i], at[i + 1]});
                    }
                    for (size_t side = 0; side < 2; ++side) {
                        if (ends[j].isEnding[k][side])
                            continue;
                        // guided by its picture on its own face: a curved strip's closing cut is no line on the end face
                        const Edge3d &piece = cut.Edges()[entry[side]];
                        const uint32_t target = side == 0 ? faces.front() : faces.back(), on = piece.faces.front();
                        const Face3d &endOn = cut.Faces()[target];
                        const Vector3 p = pointOf(piece.start), q = pointOf(piece.end);
                        const std::optional<Edge> closing = ssi::CutPicture(endOn.Map(), cut.Faces()[on].Map(), endOn.Map(), cut.Faces()[on].Map(), PictureOf(cut, on, entry[side]),
                                                                            p, q, endOn.UVOf(p * 0.875 + q * 0.125), ssi::fitTolerance);
                        if (!closing)
                            throw std::invalid_argument("Fillet: the end of a strip could not be drawn on the face" + where);
                        builder.AddPicture(index[target], {*closing, entry[side], piece.start, piece.end});
                    }
                }
            // where isPast: the edge from p to t inside own[0] now
            std::map<uint32_t, uint32_t> gained;
            for (const auto &[v, mitre] : mitres)
                if (mitre.isPast) {
                    const std::optional<uint32_t> e = edgeAt(mitreAt.at(v)[1], [&, v = v](uint32_t e) { return isBorderOfStrip(e) && farEnd(e, mitreAt.at(v)[1]) == mitreAt.at(v)[2]; });
                    if (!e)
                        throw std::invalid_argument("Fillet: the edge between the two fillets' ends at " + PointText(s.Vertices()[v].point) + " could not be found");
                    isCapped[*e] = true;
                    gained[v] = keptFaceOf(*e);
                }
            for (uint32_t e = 0; e < (uint32_t)cut.Edges().size(); ++e)
                if (isBorderOfStrip(e) && !isCapped[e])
                    return byTool("an edge near " + PointText(OnCurve(cut.Edges()[e], 0.5)));
            for (const auto &[v, mitre] : mitres) {
                const auto &[vq, atCrease, vt] = mitreAt.at(v);
                const size_t first = mitre.ends[0].first, second = mitre.ends[1].first;
                const uint32_t vm = mitre.isPast ? builder.AddVertex(mitre.m) : atCrease;
                const Vector3 &q = pointOf(vq), top = mitre.isPast ? mitre.m : pointOf(vm);
                const auto on = [&](size_t j, const Vector3 &p) { return NearestCopy(fillets[j], p, chains[j].middle); };
                const auto refuse = [&]() { throw std::invalid_argument("Fillet: the two fillet faces' cut at " + PointText(s.Vertices()[v].point) + " could not be drawn"); };
                const uint32_t ridge = builder.AddEdge(vq, vm, face + (uint32_t)first);
                for (const size_t j : {first, second}) {
                    const Edge guide = RidgeGuide(fillets[j], fillets[j == first ? second : first], on(j, q), on(j, top));
                    const std::optional<Edge> picture = ssi::CutPicture(fillets[j], fillets[first], fillets[second], fillets[j], guide, q, top, ExactPointAtFraction(guide, 0.125),
                                                                        ssi::fitTolerance, {true, false});
                    if (!picture)
                        refuse();
                    pictures[j].push_back({*picture, ridge, vq, vm});
                }
                if (!mitre.isPast)
                    continue;
                const Face3d &own = cut.Faces()[gained.at(v)];
                const uint32_t onOwn = index[gained.at(v)];
                const std::array<uint32_t, 2> &sides = mitre.ends[0].second == 0 ? chains[first].chain.faces.front() : chains[first].chain.faces.back();
                const Vector3 &p = pointOf(atCrease), &t = pointOf(vt);
                const std::optional<Edge> further = std::visit([&](const auto &l) { return l.PictureOn(own, p, top); }, chains[first].lines[sides[0] == mitre.own[0] ? 0 : 1]);
                const Line across(own.UVOf(top), own.UVOf(t));
                const Vector3 beside = ToXYZ(own.Map(), across.Start() * 0.875 + across.End() * 0.125);
                const std::optional<Edge> onWall = ssi::CutPicture(own.Map(), own.Map(), fillets[second], own.Map(), across, top, t, own.UVOf(beside), ssi::fitTolerance);
                const std::optional<Edge> onFillet = ssi::CutPicture(fillets[second], own.Map(), fillets[second], own.Map(), across, top, t, on(second, beside), ssi::fitTolerance);
                if (!further || !onWall || !onFillet)
                    refuse();
                const uint32_t contact = builder.AddEdge(atCrease, vm, onOwn), end = builder.AddEdge(vm, vt, onOwn);
                builder.AddPicture(onOwn, {*further, contact, atCrease, vm});
                pictures[first].push_back({Line(on(first, p), on(first, top)), contact, atCrease, vm});
                builder.AddPicture(onOwn, {*onWall, end, vm, vt});
                pictures[second].push_back({*onFillet, end, vm, vt});
            }
            for (const uint32_t v : joints) {
                const std::vector<std::pair<size_t, size_t>> &list = endsAt.at(v);
                const std::array<Vector3, 2> &touch = ends[list[0].first].contact[list[0].second];
                const uint32_t va = NearestVertex(cut, touch[0]), vb = NearestVertex(cut, touch[1]);
                const uint32_t arc = builder.AddEdge(va, vb, face + (uint32_t)list[0].first);
                for (const auto &[j, k] : list)
                    pictures[j].push_back({Line(NearestCopy(fillets[j], pointOf(va), chains[j].middle), NearestCopy(fillets[j], pointOf(vb), chains[j].middle)), arc, va, vb});
            }
            struct CornerFace {
                SurfaceMap map;
                std::vector<Shape3dBuilder::Picture> pictures;
                bool isReversed = false;
            };
            std::vector<CornerFace> cornerFaces;
            for (const auto &[v, corner] : cornerAt) {
                if (const auto ring = ringAt.find(v); ring != ringAt.end()) {
                    const Vector3 at = s.Vertices()[v].point;
                    const std::vector<SetbackBorder> &border = ring->second.border;
                    const SetbackPatch patch = SetbackPatchOf(border, ring->second.centre, ring->second.toward);
                    const size_t n = border.size();
                    const uint32_t first = face + (uint32_t)(m + cornerFaces.size()), centre = builder.AddVertex(patch.centre);
                    const auto edgeBetween = [&](uint32_t p, uint32_t q) {
                        for (uint32_t e = 0; e < (uint32_t)cut.Edges().size(); ++e)
                            if ((cut.Edges()[e].start == p && cut.Edges()[e].end == q) || (cut.Edges()[e].start == q && cut.Edges()[e].end == p))
                                return e;
                        throw std::invalid_argument("Fillet: the setback corner's border at " + PointText(at) + " was lost in the imprint");
                    };
                    std::vector<uint32_t> starts, middles;
                    for (size_t i = 0; i < n; ++i) {
                        starts.push_back(NearestVertex(cut, border[i].points[0]));
                        middles.push_back(border[i].isArc ? builder.AddVertex(patch.middles[i]) : NearestVertex(cut, patch.middles[i]));
                    }
                    std::vector<std::array<std::array<uint32_t, 3>, 2>> halves;
                    for (size_t i = 0; i < n; ++i) {
                        const uint32_t end = starts[(i + 1) % n];
                        if (!border[i].isArc) {
                            const uint32_t a = edgeBetween(starts[i], middles[i]), b = edgeBetween(middles[i], end);
                            halves.push_back({{{a, cut.Edges()[a].start, cut.Edges()[a].end}, {b, cut.Edges()[b].start, cut.Edges()[b].end}}});
                            continue;
                        }
                        const size_t j = ring->second.of[i] / 2;
                        const auto onFillet = [&](const Vector3 &p) { return NearestCopy(fillets[j], p, chains[j].middle); };
                        const Vertex from = onFillet(pointOf(starts[i])), middle = onFillet(patch.middles[i]), to = onFillet(pointOf(end));
                        const uint32_t a = builder.AddEdge(starts[i], middles[i], face + (uint32_t)j), b = builder.AddEdge(middles[i], end, face + (uint32_t)j);
                        pictures[j].push_back({Line(from, middle), a, starts[i], middles[i]});
                        pictures[j].push_back({Line(middle, to), b, middles[i], end});
                        halves.push_back({{{a, starts[i], middles[i]}, {b, middles[i], end}}});
                    }
                    std::vector<uint32_t> spokes;
                    for (size_t i = 0; i < n; ++i)
                        spokes.push_back(builder.AddEdge(middles[i], centre, first + (uint32_t)i));
                    for (size_t k = 0; k < n; ++k) {
                        const size_t b = (k + n - 1) % n;
                        const BSplineMap &piece = patch.pieces[k];
                        const std::map<uint32_t, Vertex> uv{{starts[k], {0.0, 0.0}}, {middles[k], {piece.uScale, 0.0}}, {centre, {piece.uScale, piece.vScale}}, {middles[b], {0.0, piece.vScale}}};
                        std::vector<Shape3dBuilder::Picture> sides;
                        for (const std::array<uint32_t, 3> &e : {halves[k][0], halves[b][1], std::array<uint32_t, 3>{spokes[k], middles[k], centre}, std::array<uint32_t, 3>{spokes[b], middles[b], centre}})
                            sides.push_back({Line(uv.at(e[1]), uv.at(e[2])), e[0], e[1], e[2]});
                        // the piece faces the way its end arc's fillet face does: tangent there, on the same side
                        const size_t arc = border[k].isArc ? k : b, j = ring->second.of[arc] / 2;
                        const Vertex onArc = border[k].isArc ? Vertex{0.5 * piece.uScale, 0.0} : Vertex{0.0, 0.5 * piece.vScale};
                        const Vector3 along = Normal(fillets[j], NearestCopy(fillets[j], piece.ToXYZ(onArc), chains[j].middle));
                        const bool isFilletReversed = chains[j].at.isOuter != chains[j].isAway;
                        cornerFaces.push_back({piece, std::move(sides), (Dot(piece.Normal(onArc), along) > 0.0) == isFilletReversed});
                    }
                    continue;
                }
                const Vector3 towards = s.Vertices()[v].point - corner.centre;
                const Vector3 across = std::abs(towards.x) <= std::abs(towards.y) && std::abs(towards.x) <= std::abs(towards.z) ? Vector3{1.0, 0.0, 0.0}
                                       : std::abs(towards.y) <= std::abs(towards.z)                                         ? Vector3{0.0, 1.0, 0.0}
                                                                                                                             : Vector3{0.0, 0.0, 1.0};
                const SurfaceMap sphere = SphereMap{AxisSystem(corner.centre, Cross(towards, across), towards), r};
                const auto onSphere = [&](const Vector3 &p) { return NearestCopy(sphere, p, Vertex{}); };
                std::vector<Shape3dBuilder::Picture> arcs;
                for (const auto &[j, k] : endsAt.at(v)) {
                    const std::array<uint32_t, 2> &sides = k == 0 ? chains[j].chain.faces.front() : chains[j].chain.faces.back();
                    const uint32_t va = NearestVertex(cut, corner.touch.at(sides[0])), vb = NearestVertex(cut, corner.touch.at(sides[1]));
                    const Vector3 pa = cut.Vertices()[va].point, pb = cut.Vertices()[vb].point;
                    const std::optional<ssi::CutPoint> c = chains[j].at.ball.CentreNear(corner.centre, pa - corner.centre);
                    if (!c)
                        throw std::invalid_argument("Fillet: no ball of radius " + NumberText(r) + " touches both faces at " + PointText(corner.centre));
                    const SurfaceMap through = PlaneMap{AxisSystem(corner.centre, c->tangent, pa - corner.centre)};
                    const uint32_t arc = builder.AddEdge(va, vb, face + (uint32_t)j);
                    pictures[j].push_back({Line(NearestCopy(fillets[j], pa, chains[j].middle), NearestCopy(fillets[j], pb, chains[j].middle)), arc, va, vb});
                    const std::optional<Edge> onBall = ssi::CutPicture(sphere, sphere, through, sphere, Line(onSphere(pa), onSphere(pb)), pa, pb,
                                                                       onSphere(pa * 0.875 + pb * 0.125), ssi::fitTolerance);
                    if (!onBall)
                        throw std::invalid_argument("Fillet: the corner's ball could not be drawn at " + PointText(s.Vertices()[v].point));
                    arcs.push_back({*onBall, arc, va, vb});
                }
                // a sphere's normal points away from its centre
                cornerFaces.push_back({sphere, std::move(arcs), !corner.isOuter});
            }
            for (size_t j = 0; j < m; ++j) {
                builder.AddFace(fillets[j], std::move(pictures[j]));
                // isAway: the fillet face's normal points away from the ball's centre
                builder.AddShell(Shell3d{{{face + (uint32_t)j, chains[j].at.isOuter != chains[j].isAway}}});
            }
            for (size_t c = 0; c < cornerFaces.size(); ++c) {
                builder.AddFace(cornerFaces[c].map, std::move(cornerFaces[c].pictures));
                builder.AddShell(Shell3d{{{face + (uint32_t)(m + c), cornerFaces[c].isReversed}}});
            }
            FaceSources sources;
            Shape3d out = builder.Build(nullptr, &sources);
            out.Assemble();
            out.TakeSolidProps(sources);
            // a radius too large for a face between two rounded edges lets their strips overlap: only the result's check sees it
            if (const std::vector<std::string> problems = out.Check(); !problems.empty())
                throw std::invalid_argument("Fillet: size " + NumberText(r) + " gives no valid solid (" + problems.front() +
                                            "): it may be too large for a face between the rounded edges");
            const auto openShells = [](const Shape3d &x) { return std::count_if(x.Shells().begin(), x.Shells().end(), [&](const Shell3d &h) { return !h.IsClosed(x); }); };
            if (openShells(out) > openShells(s))
                throw std::invalid_argument("Fillet: size " + NumberText(r) + " leaves the solid open at an end of a rounded edge");
            return out;
        }

        // the seam opposite the arc's middle
        ChainFillet CylinderChain(const Shape3d &s, uint32_t edge, const Chain &chain, double r, const ssi::EdgeBall &at, const Vector3 &direction) {
            const Vector3 first = s.Vertices()[chain.vertices.front()].point, last = s.Vertices()[chain.vertices.back()].point;
            const std::optional<ssi::CutPoint> centre = at.ball.CentreNear(first, last - first);
            if (!centre)
                throw std::invalid_argument("Fillet: no ball of radius " + NumberText(r) + " touches both faces of edge " + s.EdgeText(edge));
            const Vector3 along = direction * (Dot(direction, centre->tangent) < 0.0 ? -1.0 : 1.0);
            const Vector3 toA = at.ball.OnA(centre->x) - centre->x, toB = at.ball.OnB(centre->x) - centre->x;
            const double length = Norm(last - first);
            const SurfaceMap fillet = CylinderMap{AxisSystem(centre->x, along, Normalized(toA + toB) * -1.0), r};
            return {edge, chain, at, {StraightContact{centre->x + toA, along, length, 8.0 * r}, StraightContact{centre->x + toB, along, length, 8.0 * r}},
                    fillet, nullptr, Vertex{std::numbers::pi * r, 0.0}, true};
        }

        // each of the chain's angles taken next to the one before
        Vector3 ToChainMiddle(const Shape3d &s, const Chain &chain, const AxisSystem &about) {
            const auto angleOf = [&](const Vector3 &p) { return PositiveAngleOf(about.ToHV(p)); };
            const double from = angleOf(s.Vertices()[chain.vertices.front()].point);
            double to = from;
            for (size_t i = 0; i < chain.edges.size(); ++i)
                for (const Vector3 &p : {OnCurve(s.Edges()[chain.edges[i]], 0.5), s.Vertices()[chain.vertices[i + 1]].point})
                    to += std::remainder(angleOf(p) - to, 2.0 * std::numbers::pi);
            return about.InPlaneDirection(0.5 * (from + to));
        }

        ChainFillet TorusChain(const Shape3d &s, uint32_t edge, const Chain &chain, const ssi::EdgeBall &at, const TorusMap &about) {
            const Vector3 toMiddle = ToChainMiddle(s, chain, about.frame), centre = about.frame.Origin() + toMiddle * about.majorRadius;
            TorusMap torus = about;
            torus.frame = AxisSystem(about.frame.Origin(), about.frame.Normal(), toMiddle * -1.0);
            const SurfaceMap fillet = torus;
            const Vertex middle{std::numbers::pi * (torus.majorRadius + torus.minorRadius), ToUV(fillet, at.ball.PointAt(centre, 0.5 * at.ball.Opening(centre))).y};
            const double towardsStart = PositiveAngleOf(torus.frame.ToHV(s.Vertices()[chain.vertices.front()].point)) < std::numbers::pi ? -1.0 : 1.0;
            return {edge, chain, at,
                    {CircleContact{fillet, NearestCopy(fillet, at.ball.OnA(centre), middle).y, towardsStart},
                     CircleContact{fillet, NearestCopy(fillet, at.ball.OnB(centre), middle).y, towardsStart}},
                    fillet, nullptr, middle, true};
        }

        // a (u, v) on a B-spline face, or one moved along its normal, within the range of its knots
        bool IsOnSupport(const SurfaceMap &support, const std::optional<Vertex> &uv) {
            const OffsetMap *moved = std::get_if<OffsetMap>(&support);
            const BSplineMap *b = moved ? &moved->base : std::get_if<BSplineMap>(&support);
            if (!b || !uv)
                return true;
            const double U = uv->x / (moved ? moved->uScale : b->uScale), V = uv->y / (moved ? moved->vScale : b->vScale);
            return (b->isUClosed || (U >= b->uKnots[b->uDegree] && U <= b->uKnots[b->UCount()])) && (b->isVClosed || (V >= b->vKnots[b->vDegree] && V <= b->vKnots[b->VCount()]));
        }

        // marched on beyond the chain's two ends by eight steps of the radius, so that the end cuts lie on the surface; one shorter step last where a
        // B-spline face's surface ends
        ChainFillet GeneralChain(const Shape3d &s, uint32_t edge, const Chain &chain, double r, const ssi::EdgeBall &at) {
            const auto centreNear = [&](const Vector3 &p, const Vector3 &direction) {
                const std::optional<ssi::CutPoint> c = at.ball.CentreNear(p, direction);
                if (!c)
                    throw std::invalid_argument("Fillet: no ball of radius " + NumberText(r) + " touches both faces of edge " + s.EdgeText(edge) + " near " + PointText(p));
                return *c;
            };
            std::vector<ssi::CutPoint> centres;
            for (size_t i = 0; i < chain.edges.size(); ++i) {
                const Edge3d &e = s.Edges()[chain.edges[i]];
                const bool isForward = e.start == chain.vertices[i];
                for (int k = i == 0 ? 0 : 1; k <= 8; ++k) {
                    const double t = isForward ? (double)k / 8.0 : 1.0 - (double)k / 8.0;
                    const Vector3 ahead = OnCurve(e, std::min(1.0, t + 1.0 / 64.0)) - OnCurve(e, std::max(0.0, t - 1.0 / 64.0));
                    centres.push_back(centreNear(OnCurve(e, t), ahead * (isForward ? 1.0 : -1.0)));
                }
            }
            const auto marched = [&](ssi::CutPoint from, double way) {
                const Vector3 own = from.x, other = (way < 0.0 ? centres.back() : centres.front()).x;
                std::vector<ssi::CutPoint> more;
                const auto next = [&](double step) -> std::optional<ssi::CutPoint> {
                    const std::optional<ssi::CutPoint> c = at.ball.CentreNear(from.x + from.tangent * (way * step), from.tangent);
                    if (!c || !std::isfinite(Norm(c->x) + Norm(c->tangent) + Norm(c->curvature) + Norm(c->third)))
                        return std::nullopt;
                    // where a surface carried on folds back the nearest centre lies behind, or beyond the fold: ahead, within 60 degrees of the line
                    const Vector3 chord = c->x - from.x;
                    const double ahead = Dot(chord, from.tangent) * way;
                    if (!(ahead > 0.5 * Norm(chord)) || !(Dot(c->tangent, from.tangent) > 0.5))
                        return std::nullopt;
                    if (IsOnSupport(at.ball.MovedA(), c->uv[0]) && IsOnSupport(at.ball.MovedB(), c->uv[1]))
                        return c;
                    // past a B-spline support's border its polynomial goes on, a plane for ever, a curved one until it folds: the centres between
                    // have to be there as well, in order, the line turned by less than 60 degrees
                    double previous = 0.0;
                    for (const double f : {0.25, 0.5, 0.75}) {
                        const std::optional<ssi::CutPoint> between = at.ball.CentreNear(from.x * (1.0 - f) + c->x * f, from.tangent);
                        const double along = between ? Dot(between->x - from.x, from.tangent) * way : 0.0;
                        if (!between || !(along > previous && along < ahead) || !(Dot(between->tangent, from.tangent) > 0.5))
                            return std::nullopt;
                        previous = along;
                    }
                    return c;
                };
                while (more.size() < 8) {
                    std::optional<ssi::CutPoint> c = next(r);
                    const bool isLast = !c;
                    // the one last step up to the support's end: the longest of six halvings
                    for (double step = 0.5 * r; !c && step >= r / 64.0; step *= 0.5)
                        c = next(step);
                    // a chain most of the way round a closed line: half way to its other end, so that the surface does not run over itself
                    if (!c || Norm(c->x - other) < Norm(c->x - own))
                        break;
                    more.push_back(*c);
                    from = *c;
                    if (isLast)
                        break;
                }
                return more;
            };
            const std::vector<ssi::CutPoint> before = marched(centres.front(), -1.0), after = marched(centres.back(), 1.0);
            centres.insert(centres.begin(), before.rbegin(), before.rend());
            centres.insert(centres.end(), after.begin(), after.end());
            const auto surface = std::make_shared<const ssi::RollingBallSurface>(at.ball, centres, false);
            const Vector3 ahead = centres[before.size()].tangent;
            const std::array<Vector3, 2> endCentres{centreNear(s.Vertices()[chain.vertices.front()].point, ahead).x,
                                                    centreNear(s.Vertices()[chain.vertices.back()].point, ahead).x};
            const Edge3d &mid = s.Edges()[chain.edges[chain.edges.size() / 2]];
            const Vector3 middle = centreNear(OnCurve(mid, 0.5), ahead).x;
            const auto ball = std::make_shared<const ssi::RollingBall>(at.ball);
            return {edge, chain, at, {GeneralContact{ball, surface, true, endCentres, middle, 8.0 * r}, GeneralContact{ball, surface, false, endCentres, middle, 8.0 * r}},
                    std::nullopt, surface, Vertex{}, surface->IsAway()};
        }

        ChainFillet ChainOf(const Shape3d &s, uint32_t edge, const Chain &chain, double r, const ssi::EdgeBall &at) {
            if (const std::optional<Vector3> direction = at.ball.CommonDirection())
                return CylinderChain(s, edge, chain, r, at, *direction);
            const Edge3d &rounded = s.Edges()[edge];
            const Vector3 middle = OnCurve(rounded, 0.5);
            if (const std::optional<ssi::CutPoint> centre = at.ball.CentreNear(middle, OnCurve(rounded, 0.5 + 1.0 / 64.0) - middle))
                if (const std::optional<TorusMap> torus = at.ball.TorusAt(centre->x))
                    return TorusChain(s, edge, chain, at, *torus);
            return GeneralChain(s, edge, chain, r, at);
        }

        bool IsAwayFrom(const BSplineMap &map, const Vertex &uv, const Vector3 &centre) { return Dot(map.Normal(uv), map.ToXYZ(uv) - centre) > 0.0; }

        // the same contact lines, the face the G2 section carried along: extruded along a straight chain, revolved about a
        // torus's axis, the contact lines beyond the chain's ends as the circular fillet's
        ChainFillet CurvatureChain(const Shape3d &s, const ChainFillet &c) {
            if (!c.fixed)
                throw std::invalid_argument("Fillet: continuity = px.Curvature: edge " + s.EdgeText(c.edge) + " has a fillet face that is neither a cylinder nor a torus: not built yet");
            ChainFillet g = c;
            g.isCurvature = true;
            if (const CylinderMap *cylinder = std::get_if<CylinderMap>(&*c.fixed)) {
                const StraightContact &line = std::get<StraightContact>(c.lines[0]);
                const Vector3 centre = cylinder->frame.Origin(), &along = cylinder->frame.Normal();
                const BSplineMap map = G2Section(c.at.ball, centre, along).Extruded(along, -line.reach, line.length + line.reach);
                g.middle = {map.uScale * 0.5 * line.length, 0.5 * map.vScale};
                g.isAway = IsAwayFrom(map, {0.0, 0.5 * map.vScale}, centre);
                g.fixed = map;
                return g;
            }
            const TorusMap &torus = std::get<TorusMap>(*c.fixed);
            const Vector3 radial = torus.frame.XDirection() * -1.0, centre = torus.frame.Origin() + radial * torus.majorRadius;
            const BSplineMap map = G2Section(c.at.ball, centre, torus.frame.YDirection()).Revolved(torus.frame, radial);
            g.middle = {map.uScale * std::numbers::pi, 0.5 * map.vScale};
            g.isAway = IsAwayFrom(map, g.middle, centre);
            g.fixed = map;
            return g;
        }

        // a closed chain's strips taken out between its two drawn contact lines and the band's face put in, its seam at u = 0
        // from the one's vertex to the other's; middle: (u, v) in the copy the band lies in, contactV: the lines' v there
        Shape3d ClosedBand(const Shape3d &s, uint32_t edge, const Chain &chain, const std::vector<FaceCurve> &contacts, const SurfaceMap &band, const Vertex &middle,
                           const std::array<double, 2> &contactV, bool isReversed, const std::string &call) {
            const auto onBand = [&](const Vector3 &p) {
                const Vertex uv = ToUV(band, p);
                return Vertex{uv.x, NearestCopy(band, uv, middle).y};
            };
            Shape3d cut = s;
            const std::vector<uint32_t> made = cut.Imprint(contacts);
            if (made.empty())
                throw std::invalid_argument(call + ": the contact lines cut nothing off (edge " + s.EdgeText(edge) + ")");
            std::vector<bool> isDropped(cut.Faces().size(), false);
            for (const uint32_t e : chain.edges) {
                const Edge3d &before = s.Edges()[e];
                if (cut.Edges().size() <= e || !(cut.Vertices()[cut.Edges()[e].start].point == s.Vertices()[before.start].point) ||
                    !(cut.Vertices()[cut.Edges()[e].end].point == s.Vertices()[before.end].point))
                    throw std::invalid_argument(call + ": the edge was renumbered by the imprint (edge " + s.EdgeText(e) + ")");
                for (const uint32_t f : cut.Edges()[e].faces)
                    isDropped[f] = true;
            }
            Shape3dBuilder builder(cut, call, isDropped, cut.Sources(0));
            const uint32_t face = (uint32_t)std::count(isDropped.begin(), isDropped.end(), false);
            const double length = Seams(band).front().t.x;
            std::vector<Shape3dBuilder::Picture> pictures;
            std::optional<uint32_t> onA, onB;
            for (const uint32_t m : made) {
                const Edge3d &contact = cut.Edges()[m];
                const Vertex early = onBand(OnCurve(contact, 0.25)), late = onBand(OnCurve(contact, 0.75));
                const bool isOnA = std::abs(early.y - contactV[0]) < std::abs(early.y - contactV[1]), isForward = early.x < late.x;
                double from = onBand(cut.Vertices()[contact.start].point).x, to = onBand(cut.Vertices()[contact.end].point).x;
                // an end on the seam reads as 0 or as the whole length: the one its side of the edge's middle
                const double v = contactV[isOnA ? 0 : 1];
                const uint32_t atSeam = NearestVertex(cut, ToXYZ(band, {0.0, v}));
                if (contact.start == atSeam)
                    from = isForward ? 0.0 : length;
                if (contact.end == atSeam)
                    to = isForward ? length : 0.0;
                pictures.push_back({Line({from, v}, {to, v}), m, contact.start, contact.end});
                if (contact.start == atSeam || contact.end == atSeam)
                    (isOnA ? onA : onB) = atSeam;
            }
            if (!onA || !onB)
                throw std::invalid_argument(call + ": a contact line has no vertex where the edge has its own (edge " + s.EdgeText(edge) + ")");
            const uint32_t seam = builder.AddEdge(*onA, *onB, face);
            pictures.push_back({Line({0.0, contactV[0]}, {0.0, contactV[1]}), seam, *onA, *onB});
            pictures.push_back({Line({length, contactV[0]}, {length, contactV[1]}), seam, *onA, *onB});
            builder.AddFace(band, std::move(pictures));
            builder.AddShell(Shell3d{{{face, isReversed}}});
            FaceSources sources;
            Shape3d out = builder.Build(nullptr, &sources);
            out.Assemble();
            out.TakeSolidProps(sources);
            return out;
        }

        // the new face faces out of the material: away from the ball's centre at an outer edge, towards it at an inner one
        Shape3d ClosedFilleted(const Shape3d &s, uint32_t edge, const Chain &chain, double r, const ssi::EdgeBall &at, bool isCurvature) {
            // the fillet face's seam across from the chain's first vertex
            const uint32_t seamAt = chain.vertices.front();
            const Edge3d &leaving = s.Edges()[chain.edges.front()];
            const Vector3 corner = s.Vertices()[seamAt].point;
            const std::optional<ssi::CutPoint> first = at.ball.CentreNear(corner, OnCurve(leaving, leaving.start == seamAt ? 1.0 / 64.0 : 1.0 - 1.0 / 64.0) - corner);
            if (!first)
                throw std::invalid_argument("Fillet: no ball of radius " + NumberText(r) + " touches both faces of edge " + s.EdgeText(edge));
            const std::optional<TorusMap> torus = at.ball.TorusAt(first->x);
            if (!torus && std::any_of(chain.faces.begin(), chain.faces.end(), [&](const std::array<uint32_t, 2> &f) { return f != chain.faces.front(); }))
                throw std::invalid_argument("Fillet: edge " + s.EdgeText(edge) + " is one of " + std::to_string(chain.edges.size()) +
                                            " edges of a closed chain whose faces change along it and whose fillet face is no torus: not built yet");
            if (isCurvature && !torus)
                throw std::invalid_argument("Fillet: continuity = px.Curvature: closed edge " + s.EdgeText(edge) + " has a fillet face that is no torus: not built yet");
            const auto surface = torus ? nullptr : std::make_shared<const ssi::RollingBallSurface>(ssi::RollingBallSurfaceAlong(s, at, chain.edges, chain.vertices, 16));
            const Vector3 centre = torus ? first->x : surface->StartCentre();
            std::optional<BSplineMap> curvature;
            if (isCurvature) {
                const Vector3 radial = Normalized(centre - torus->frame.Origin() - torus->frame.Normal() * torus->frame.Height(centre));
                curvature = G2Section(at.ball, centre, Cross(torus->frame.Normal(), radial)).Revolved(AxisSystem(torus->frame.Origin(), torus->frame.Normal(), radial), radial);
            }
            const SurfaceMap fillet = curvature ? SurfaceMap(*curvature) : torus ? SurfaceMap(*torus) : SurfaceMap(RollingBallMap{surface});
            // u from the seam on; v in the copy next to the arc's middle (a torus's v has its own seam, on its outer equator)
            const Vertex middle = curvature ? Vertex{0.0, 0.5 * curvature->vScale} : ToUV(fillet, at.ball.PointAt(centre, 0.5 * at.ball.Opening(centre)));
            const auto onFillet = [&](const Vector3 &p) {
                const Vertex uv = ToUV(fillet, p);
                return Vertex{uv.x, NearestCopy(fillet, uv, middle).y};
            };
            const std::array<double, 2> contactV = curvature ? std::array<double, 2>{0.0, curvature->vScale} : torus ? std::array<double, 2>{onFillet(at.ball.OnA(centre)).y, onFillet(at.ball.OnB(centre)).y}
                                                         : std::array<double, 2>{0.0, surface->Across()};
            const auto centreAt = [&](uint32_t vertex) {
                if (vertex == seamAt)
                    return centre;
                const std::optional<ssi::CutPoint> c = at.ball.CentreNear(s.Vertices()[vertex].point, first->tangent);
                if (!c)
                    throw std::invalid_argument("Fillet: no ball of radius " + NumberText(r) + " touches both faces at " + PointText(s.Vertices()[vertex].point));
                return c->x;
            };
            std::vector<FaceCurve> contacts;
            for (size_t i = 0; i < chain.edges.size(); ++i) {
                const Edge3d &piece = s.Edges()[chain.edges[i]];
                const Vector3 from = centreAt(piece.start), to = centreAt(piece.end);
                for (const bool isA : {true, false}) {
                    const uint32_t f = chain.faces[i][isA ? 0 : 1];
                    const SurfaceMap &base = s.Faces()[f].Map();
                    const MovedFace as = MovedAs(base, isA ? at.ball.A() : at.ball.B(), isA ? at.ball.TowardsA() : at.ball.TowardsB(), OnCurve(piece, 0.5));
                    const SurfaceMap &moved = as.moved;
                    const Edge &guide = PictureOf(s, f, chain.edges[i]);
                    const std::optional<Edge> onMoved = ssi::CutPicture(moved, at.ball.MovedA(), at.ball.MovedB(), base, guide, from, to,
                                                                        ToUV(moved, ToXYZ(base, ExactPointAtFraction(guide, 0.125))), ssi::fitTolerance);
                    if (!onMoved)
                        throw std::invalid_argument("Fillet: the contact line on face " + std::to_string(f) + " could not be drawn (edge " + s.EdgeText(edge) + ")");
                    for (const Edge &part : OverSeams(s.Faces()[f], as.OnFace(*onMoved)))
                        contacts.push_back({f, part, FaceCurve::Kind::Drawn});
                }
            }
            return ClosedBand(s, edge, chain, contacts, fillet, middle, contactV, at.isOuter != (curvature ? IsAwayFrom(*curvature, middle, centre) : (torus || surface->IsAway())), "Fillet");
        }

    }

    namespace {

        // the nearest middle, not the same ends: a rounded edge next to it shortened it
        std::optional<uint32_t> EdgeAgain(const Shape3d &now, const Shape3d &before, uint32_t edge, const ssi::EdgeBall &at) {
            const Vector3 middle = OnCurve(before.Edges()[edge], 0.5);
            const auto isOn = [&](uint32_t f, uint32_t of) { return ssi::IsOnOneSurface(now.Faces()[f], before.Faces()[of]); };
            std::optional<uint32_t> best;
            for (uint32_t e = 0; e < (uint32_t)now.Edges().size(); ++e) {
                const Edge3d &x = now.Edges()[e];
                if (x.faces.size() != 2 || !((isOn(x.faces[0], at.a) && isOn(x.faces[1], at.b)) || (isOn(x.faces[1], at.a) && isOn(x.faces[0], at.b))))
                    continue;
                if (!best || Norm(OnCurve(x, 0.5) - middle) < Norm(OnCurve(now.Edges()[*best], 0.5) - middle))
                    best = e;
            }
            return best;
        }

    }

    namespace {

        // the faces of now that before has not, and those before avoided; openAt carried by the vertices' points
        Avoided AvoidedAfter(const Shape3d &before, const Shape3d &now, const Avoided &avoided) {
            Avoided out{std::vector<bool>(now.Faces().size(), true), {}};
            for (uint32_t f = 0; f < (uint32_t)now.Faces().size(); ++f)
                for (uint32_t g = 0; g < (uint32_t)before.Faces().size(); ++g) {
                    if (!ssi::IsOnOneSurface(now.Faces()[f], before.Faces()[g]))
                        continue;
                    if (!avoided.isFace[g])
                        out.isFace[f] = false;
                    for (const auto &[face, vertex] : avoided.openAt)
                        if (face == g)
                            if (const std::optional<uint32_t> v = VertexAt(now, before.Vertices()[vertex].point))
                                out.openAt.insert({f, *v});
                }
            return out;
        }

        // three chains at a vertex, two of one sense and one of the other: the odd one first, alone; the end arc of its
        // fillet then joins the pair into one tangent chain
        struct MixedCorner {
            uint32_t vertex = 0;
            size_t odd = 0;
            std::array<size_t, 2> pair{};
        };

        std::vector<MixedCorner> MixedCornersOf(const std::vector<ChainFillet> &chains, const std::map<uint32_t, std::vector<size_t>> &endsAt, const std::set<uint32_t> &joints) {
            std::vector<MixedCorner> out;
            for (const auto &[v, list] : endsAt) {
                if (joints.count(v) || list.size() != 3 || std::any_of(list.begin(), list.end(), [&](size_t j) { return chains[j].isChamfer; }))
                    continue;
                for (size_t i = 0; i < 3; ++i) {
                    const size_t a = list[(i + 1) % 3], b = list[(i + 2) % 3];
                    if (chains[a].at.isOuter == chains[b].at.isOuter && chains[list[i]].at.isOuter != chains[a].at.isOuter)
                        out.push_back({v, list[i], {a, b}});
                }
            }
            return out;
        }

        // each chain's round. Two chains ending at one vertex: the second a round later, the first's face its end face there,
        // whose end rule makes their cut; three chamfers at one vertex in three rounds, so that they meet in one point; a mixed
        // corner's odd chain before its pair. In one round: chains joined tangentially, a corner of three of one sense, a mixed
        // corner's pair. Chains left meeting in one later round are parted in that round's own call
        std::vector<int> RoundsOf(const Shape3d &s, const std::vector<ChainFillet> &chains, const std::map<uint32_t, std::vector<size_t>> &endsAt,
                                  const std::vector<MixedCorner> &mixed, const std::set<uint32_t> &joints) {
            std::vector<size_t> group(chains.size());
            for (size_t j = 0; j < chains.size(); ++j)
                group[j] = j;
            const auto join = [&](size_t a, size_t b) {
                const size_t from = group[b], to = group[a];
                std::replace(group.begin(), group.end(), from, to);
            };
            const auto isMixed = [&](uint32_t v) { return std::any_of(mixed.begin(), mixed.end(), [&](const MixedCorner &c) { return c.vertex == v; }); };
            const auto isChamfered = [&](const std::vector<size_t> &list) { return std::all_of(list.begin(), list.end(), [&](size_t j) { return chains[j].isChamfer; }); };
            for (const auto &[v, list] : endsAt)
                if (joints.count(v) || (list.size() == 3 && !isMixed(v) && !isChamfered(list)))
                    for (const size_t j : list)
                        join(list.front(), j);
            for (const MixedCorner &c : mixed)
                join(c.pair[0], c.pair[1]);
            std::vector<int> round(chains.size(), 0);
            const auto raise = [&](size_t j, int to) {
                for (size_t k = 0; k < chains.size(); ++k)
                    if (group[k] == group[j])
                        round[k] = to;
            };
            const auto isAlone = [&](size_t j) { return std::count(group.begin(), group.end(), group[j]) == 1; };
            const auto settle = [&]() {
                for (size_t pass = 0;; ++pass) {
                    const auto early = std::find_if(mixed.begin(), mixed.end(), [&](const MixedCorner &c) { return round[c.pair[0]] <= round[c.odd]; });
                    if (early == mixed.end())
                        return;
                    if (group[early->odd] == group[early->pair[0]] || pass > mixed.size() * chains.size())
                        throw std::invalid_argument("Fillet: inner and outer edges alternate round a face, at " + PointText(s.Vertices()[early->vertex].point) +
                                                    " among others: no order rounds each inner edge before or after the outer ones it meets: not built yet");
                    raise(early->pair[0], round[early->odd] + 1);
                }
            };
            settle();
            const auto isJoined = [&](size_t j) { return joints.count(chains[j].chain.vertices.front()) || joints.count(chains[j].chain.vertices.back()); };
            for (const auto &[v, list] : endsAt) {
                if (joints.count(v) || std::any_of(list.begin(), list.end(), [&](size_t j) { return round[j] != 0; }))
                    continue;
                if (list.size() == 2) {
                    // `Mitre`: both in one round
                    if (MitresSingleChains() || (isJoined(list[1]) && isJoined(list[0]))) {
                        if (chains[list[0]].isChamfer || chains[list[0]].isCurvature)
                            throw std::invalid_argument((chains[list[0]].isChamfer ? "Chamfer" : "Fillet: continuity = px.Curvature") +
                                                        std::string(": two tangent chains of several faces meet at ") + PointText(s.Vertices()[v].point) + ": not built yet");
                        continue;
                    }
                    raise(isJoined(list[1]) || (!isAlone(list[1]) && isAlone(list[0])) ? list[0] : list[1], 1);
                    settle();
                }
                if (list.size() == 3 && isChamfered(list) && std::none_of(list.begin(), list.end(), isJoined)) {
                    round[list[1]] = 1;
                    round[list[2]] = 2;
                }
            }
            return round;
        }

        // the new face of done the chain's ball touches the middle of
        uint32_t FilletFaceOf(const Shape3d &s, const Shape3d &done, const Avoided &avoided, const ChainFillet &c) {
            const Vector3 middle = OnCurve(s.Edges()[c.edge], 0.5);
            const std::optional<ssi::CutPoint> centre = c.at.ball.CentreNear(middle, OnCurve(s.Edges()[c.edge], 0.5 + 1.0 / 64.0) - middle);
            std::optional<uint32_t> best;
            double least = std::numeric_limits<double>::infinity();
            if (centre) {
                const Vector3 p = c.at.ball.PointAt(centre->x, 0.5 * c.at.ball.Opening(centre->x));
                for (uint32_t f = 0; f < (uint32_t)done.Faces().size(); ++f)
                    if (avoided.isFace[f])
                        if (const double off = Norm(done.Faces()[f].PointAt(done.Faces()[f].UVOf(p)) - p); off < least) {
                            least = off;
                            best = f;
                        }
            }
            if (!best)
                throw std::invalid_argument("Fillet: the fillet face of edge " + s.EdgeText(c.edge) + " was lost before the edges it meets");
            return *best;
        }

        // the later rounds (`RoundsOf`) each in a further call (again)
        template <class Again>
        Shape3d InRounds(const Shape3d &s, const std::vector<ChainFillet> &chains, double r, const std::set<uint32_t> &joints, const Setbacks &setbacks, const Avoided &avoided,
                         const Again &again) {
            std::map<uint32_t, std::vector<size_t>> endsAt;
            for (size_t j = 0; j < chains.size(); ++j)
                for (const uint32_t v : {chains[j].chain.vertices.front(), chains[j].chain.vertices.back()})
                    endsAt[v].push_back(j);
            for (size_t j = 0; j < chains.size(); ++j) {
                const std::optional<size_t> covered = CoveredSideOf(s, chains[j]);
                if (!covered)
                    continue;
                if (joints.count(chains[j].chain.vertices.front()) || joints.count(chains[j].chain.vertices.back()) || !setbacks.empty())
                    throw std::invalid_argument("Fillet: the band of edge " + s.EdgeText(chains[j].edge) + " covers a face, " +
                                                (setbacks.empty() ? "within a tangent chain of several faces" : "with setbacks in the call") + ": not built yet");
                const Shape3d done = CoveredFilleted(s, chains[j], *covered, r);
                std::vector<uint32_t> later;
                std::vector<size_t> from;
                for (size_t i = 0; i < chains.size(); ++i) {
                    if (i == j)
                        continue;
                    const std::optional<uint32_t> e = EdgeAgain(done, s, chains[i].edge, chains[i].at);
                    if (!e)
                        throw std::invalid_argument("Fillet: edge " + s.EdgeText(chains[i].edge) + " was lost in rounding edge " + s.EdgeText(chains[j].edge) + ", whose band covers a face");
                    later.push_back(*e);
                    from.push_back(i);
                }
                return later.empty() ? done : again(done, later, AvoidedAfter(s, done, avoided), from);
            }
            const std::vector<MixedCorner> mixed = MixedCornersOf(chains, endsAt, joints);
            const std::vector<int> round = RoundsOf(s, chains, endsAt, mixed, joints);
            for (const auto &[v, values] : setbacks)
                if (const auto at = endsAt.find(v); at != endsAt.end() && (std::any_of(mixed.begin(), mixed.end(), [&, w = v](const MixedCorner &c) { return c.vertex == w; }) ||
                                                                           std::any_of(at->second.begin(), at->second.end(), [&](size_t j) { return round[j] != 0; })))
                    throw std::invalid_argument("Fillet: the setback at " + PointText(s.Vertices()[v].point) +
                                                ", where inner and outer edges meet or other rounded edges have to come first, is not built yet");
            const int last = *std::max_element(round.begin(), round.end());
            if (last == 0)
                return FilletedChains(s, chains, r, joints, setbacks);
            std::vector<ChainFillet> now;
            for (size_t j = 0; j < chains.size(); ++j)
                if (round[j] == 0)
                    now.push_back(chains[j]);
            Shape3d done = FilletedChains(s, now, r, joints, setbacks);
            for (int k = 1; k <= last; ++k) {
                std::vector<uint32_t> later;
                std::vector<size_t> from;
                for (size_t j = 0; j < chains.size(); ++j)
                    if (round[j] == k) {
                        const std::optional<uint32_t> e = EdgeAgain(done, s, chains[j].edge, chains[j].at);
                        if (!e)
                            throw std::invalid_argument("Fillet: edge " + s.EdgeText(chains[j].edge) + " was lost in rounding the edge it meets");
                        later.push_back(*e);
                        from.push_back(j);
                    }
                Avoided avoid = AvoidedAfter(s, done, avoided);
                for (const MixedCorner &c : mixed) {
                    if (round[c.pair[0]] != k)
                        continue;
                    const uint32_t face = FilletFaceOf(s, done, avoid, chains[c.odd]);
                    const Vector3 corner = s.Vertices()[c.vertex].point;
                    std::vector<uint32_t> near;
                    for (const Edge3d &e : done.Edges())
                        if (std::find(e.faces.begin(), e.faces.end(), face) != e.faces.end())
                            near.insert(near.end(), {e.start, e.end});
                    for (const size_t j : c.pair) {
                        // the chain's end there: the pair's edge next to the corner, cut back to the odd fillet's end arc
                        const Chain &chain = chains[j].chain;
                        const uint32_t edge = chain.vertices.front() == c.vertex ? chain.edges.front() : chain.edges.back();
                        const std::optional<uint32_t> e = EdgeAgain(done, s, edge, chains[j].at);
                        if (!e)
                            throw std::invalid_argument("Fillet: edge " + s.EdgeText(edge) + " was lost in rounding the edge it meets");
                        const Edge3d &x = done.Edges()[*e];
                        const uint32_t v = Norm(done.Vertices()[x.start].point - corner) < Norm(done.Vertices()[x.end].point - corner) ? x.start : x.end;
                        if (std::find(near.begin(), near.end(), v) == near.end())
                            throw std::invalid_argument("Fillet: inner and outer edges meet at " + PointText(corner) + ", and the fillet of edge " +
                                                        s.EdgeText(chains[c.odd].edge) + " does not end on edge " + s.EdgeText(edge) + ": not built yet");
                        avoid.openAt.insert({face, v});
                    }
                }
                done = again(done, later, avoid, from);
            }
            return done;
        }

        // the other edges of a call after a closed edge was rounded alone: each found again in its result (`EdgeAgain`), the
        // faces the rounding made avoided as `InRounds`' later rounds
        template <class Again>
        Shape3d RestAfterClosed(const Shape3d &before, const Shape3d &done, const std::vector<uint32_t> &edges, const std::vector<uint32_t> &closed, double r,
                                const std::string &call, const Avoided &avoided, const Again &again) {
            std::vector<uint32_t> later;
            for (const uint32_t edge : edges) {
                if (std::find(closed.begin(), closed.end(), edge) != closed.end() || std::find(later.begin(), later.end(), edge) != later.end())
                    continue;
                const std::optional<uint32_t> e = EdgeAgain(done, before, edge, BallOf(before, edge, r, call));
                if (!e)
                    throw std::invalid_argument(call + ": edge " + before.EdgeText(edge) + " was lost in rounding the closed edge it meets");
                later.push_back(*e);
            }
            if (later.empty())
                return done;
            return again(done, later, AvoidedAfter(before, done, avoided));
        }

        // the chamfer face along the chain by its borders (`EdgeChamfer`): eight points of the edge per piece, marched on beyond
        // an open chain's ends by eight lengths, as `GeneralChain`
        std::shared_ptr<const EdgeChamfer> EdgeChamferOf(const Shape3d &s, uint32_t edge, const Chain &chain, const ssi::EdgeBall &at, double dA, double dB) {
            const std::string named = "edge " + s.EdgeText(edge);
            std::vector<ssi::CutPoint> points;
            for (size_t i = 0; i < chain.edges.size(); ++i) {
                const Edge3d &e = s.Edges()[chain.edges[i]];
                const bool isForward = e.start == chain.vertices[i];
                for (int k = i == 0 ? 0 : 1; k <= 8; ++k) {
                    const double t = isForward ? (double)k / 8.0 : 1.0 - (double)k / 8.0;
                    const Vector3 ahead = OnCurve(e, std::min(1.0, t + 1.0 / 64.0)) - OnCurve(e, std::max(0.0, t - 1.0 / 64.0));
                    const std::optional<ssi::CutPoint> p = ssi::CutPointNear(at.ball.A(), at.ball.B(), OnCurve(e, t), ahead * (isForward ? 1.0 : -1.0));
                    if (!p)
                        throw std::invalid_argument("Chamfer: the faces of " + named + " meet at no angle a chamfer can cut near " + PointText(OnCurve(e, t)));
                    points.push_back(*p);
                }
            }
            const std::optional<ssi::CutPoint> centre = at.ball.CentreNear(points.front().x, points.front().tangent);
            if (!centre)
                throw std::invalid_argument("Chamfer: the faces of " + named + " meet at no angle a chamfer can cut");
            const std::array<Vector3, 2> into{at.ball.OnA(centre->x) - points.front().x, at.ball.OnB(centre->x) - points.front().x};
            if (chain.isClosed) {
                points.back() = points.front();
                return std::make_shared<const EdgeChamfer>(at.ball.A(), at.ball.B(), std::array{dA, dB}, into, points, 0, 0, true, named);
            }
            // no further than half way to the other end where the chain runs most of the way round a closed line
            const auto marched = [&](ssi::CutPoint from, double way) {
                const Vector3 own = from.x, other = (way < 0.0 ? points.back() : points.front()).x;
                std::vector<ssi::CutPoint> more;
                const auto next = [&](double step) -> std::optional<ssi::CutPoint> {
                    const std::optional<ssi::CutPoint> c = ssi::CutPointNear(at.ball.A(), at.ball.B(), from.x + from.tangent * (way * step), from.tangent);
                    return c && IsOnSupport(at.ball.A(), c->uv[0]) && IsOnSupport(at.ball.B(), c->uv[1]) ? c : std::nullopt;
                };
                while (more.size() < 8) {
                    std::optional<ssi::CutPoint> c = next(std::max(dA, dB));
                    const bool isLast = !c;
                    for (double step = 0.5 * std::max(dA, dB); !c && step >= std::max(dA, dB) / 64.0; step *= 0.5)
                        c = next(step);
                    if (!c || Norm(c->x - other) < Norm(c->x - own))
                        break;
                    more.push_back(*c);
                    from = *c;
                    if (isLast)
                        break;
                }
                return more;
            };
            const std::vector<ssi::CutPoint> before = marched(points.front(), -1.0), after = marched(points.back(), 1.0);
            points.insert(points.begin(), before.rbegin(), before.rend());
            points.insert(points.end(), after.begin(), after.end());
            return std::make_shared<const EdgeChamfer>(at.ball.A(), at.ball.B(), std::array{dA, dB}, into, points, before.size(), after.size(), false, named);
        }

        // the chamfer face faces out of the material: towards the edge at an outer one
        bool IsAwayAt(const EdgeChamfer &chamfer, const Vertex &middle, const Vector3 &onEdge) {
            return Dot(chamfer.Face().Normal(middle), onEdge - chamfer.Face().ToXYZ(middle)) > 0.0;
        }

        ChainFillet CurvedChamferChain(const Shape3d &s, uint32_t edge, const Chain &chain, const ssi::EdgeBall &at, double dA, double dB) {
            const std::shared_ptr<const EdgeChamfer> chamfer = EdgeChamferOf(s, edge, chain, at, dA, dB);
            const BSplineMap &face = chamfer->Face();
            const Vertex middle{face.uScale * 0.5 * (chamfer->Start() + chamfer->End()), 0.5 * face.vScale}, first{face.uScale * chamfer->Start(), 0.5 * face.vScale};
            return {edge, chain, at, {BorderContact{chamfer, 0}, BorderContact{chamfer, 1}}, face, nullptr, middle,
                    IsAwayAt(*chamfer, first, s.Vertices()[chain.vertices.front()].point), true};
        }

        Shape3d ClosedCurvedChamfered(const Shape3d &s, uint32_t edge, const Chain &chain, const ssi::EdgeBall &at, double dA, double dB) {
            if (std::any_of(chain.faces.begin(), chain.faces.end(), [&](const std::array<uint32_t, 2> &f) { return f != chain.faces.front(); }))
                throw std::invalid_argument("Chamfer: edge " + s.EdgeText(edge) + " is one of " + std::to_string(chain.edges.size()) +
                                            " edges of a closed chain whose faces change along it: not built yet");
            const std::shared_ptr<const EdgeChamfer> chamfer = EdgeChamferOf(s, edge, chain, at, dA, dB);
            const BSplineMap &face = chamfer->Face();
            std::vector<FaceCurve> borders;
            for (size_t i = 0; i < chain.edges.size(); ++i)
                for (size_t side = 0; side < 2; ++side) {
                    const uint32_t f = chain.faces[i][side];
                    const std::optional<Vector3> from = chamfer->PointOpposite(s.Vertices()[chain.vertices[i]].point, side),
                                                 to = chamfer->PointOpposite(s.Vertices()[chain.vertices[i + 1]].point, side);
                    const std::optional<Edge> picture = from && to ? chamfer->PictureOn(s.Faces()[f].Map(), side, *from, *to, chain.edges.size() == 1) : std::nullopt;
                    if (!picture)
                        throw std::invalid_argument("Chamfer: the border on face " + std::to_string(f) + " could not be drawn (edge " + s.EdgeText(edge) + ")");
                    for (const Edge &part : OverSeams(s.Faces()[f], *picture))
                        borders.push_back({f, part, FaceCurve::Kind::Drawn});
                }
            const Vertex first{0.0, 0.5 * face.vScale};
            const Shape3d out = ClosedBand(s, edge, chain, borders, face, {0.5 * Seams(face).front().t.x, 0.5 * face.vScale}, {0.0, face.vScale},
                                           at.isOuter != IsAwayAt(*chamfer, first, s.Vertices()[chain.vertices.front()].point), "Chamfer");
            if (const std::vector<std::string> problems = out.Check(); !problems.empty())
                throw std::invalid_argument("Chamfer: lengths " + NumberText(dA) + " and " + NumberText(dB) + " give no valid solid (" + problems.front() + ")");
            return out;
        }

        // a length is the straight distance across the edge in its face's section: on a cylinder the chord, as OCC measures
        // it; d on the edge's first face (the one first in the shape's list), d2 on the other
        ChainFillet ConeChamferChain(const Shape3d &s, uint32_t edge, const Chain &chain, const ssi::EdgeBall &at, const AxisSystem &about, double dA, double dB);

        ChainFillet ChamferChain(const Shape3d &s, uint32_t edge, const Chain &chain, const ssi::EdgeBall &at, double d, double d2) {
            if (ChamfersByBorders())
                return CurvedChamferChain(s, edge, chain, at, at.a < at.b ? d : d2, at.a < at.b ? d2 : d);
            if (!at.ball.CommonDirection()) {
                const std::optional<Axis> axis = at.ball.CommonAxis();
                if (!axis)
                    return CurvedChamferChain(s, edge, chain, at, at.a < at.b ? d : d2, at.a < at.b ? d2 : d);
                return ConeChamferChain(s, edge, chain, at, AxesAlong(axis->origin, axis->direction), at.a < at.b ? d : d2, at.a < at.b ? d2 : d);
            }
            const Vector3 first = s.Vertices()[chain.vertices.front()].point, last = s.Vertices()[chain.vertices.back()].point;
            const Vector3 along = Normalized(last - first);
            // any ball of the edge's gives the directions into its faces
            const std::optional<ssi::CutPoint> centre = at.ball.CentreNear(first, along);
            if (!centre)
                throw std::invalid_argument("Chamfer: the faces of edge " + s.EdgeText(edge) + " meet at no angle a chamfer can cut");
            const Vector3 intoA = Normalized(at.ball.OnA(centre->x) - first), intoB = Normalized(at.ball.OnB(centre->x) - first);
            const double dA = at.a < at.b ? d : d2, dB = at.a < at.b ? d2 : d;
            const auto footOn = [&](const SurfaceMap &map, const Vector3 &into, double length) {
                const CylinderMap *c = std::get_if<CylinderMap>(&map);
                if (!c)
                    return first + into * length;
                const Vector3 axis = c->frame.Origin() + c->frame.Normal() * c->frame.Height(first), out = first - axis, side = Cross(c->frame.Normal(), out);
                const double turn = 2.0 * std::asin(0.5 * length / c->radius) * (Dot(into, side) > 0.0 ? 1.0 : -1.0);
                return axis + out * std::cos(turn) + side * std::sin(turn);
            };
            const Vector3 footA = footOn(at.ball.A(), intoA, dA), footB = footOn(at.ball.B(), intoB, dB);
            const SurfaceMap face = PlaneMap{AxisSystem(footA, Cross(along, footB - footA), along)};
            const double length = Norm(last - first), reach = 8.0 * std::max(dA, dB);
            // the chamfer face faces out of the material: towards the edge at an outer one
            const bool isAway = Dot(Normal(face, Vertex{}), first - footA) > 0.0;
            return {edge, chain, at, {StraightContact{footA, along, length, reach}, StraightContact{footB, along, length, reach}}, face, nullptr, Vertex{}, isAway, true};
        }


        // about: the faces' common axis; the window's middle at the chain's middle (the angle pi), the carriers' seams
        // opposite it
        ChainFillet ConeChamferChain(const Shape3d &s, uint32_t edge, const Chain &chain, const ssi::EdgeBall &at, const AxisSystem &about, double dA, double dB) {
            const Vector3 toMiddle = ToChainMiddle(s, chain, about);
            const AxisSystem frame(about.Origin(), about.Normal(), toMiddle * -1.0);
            const Vector3 mid = OnCurve(s.Edges()[edge], 0.5);
            const std::optional<ssi::CutPoint> centre = at.ball.CentreNear(mid, OnCurve(s.Edges()[edge], 0.5 + 1.0 / 64.0) - mid);
            if (!centre)
                throw std::invalid_argument("Chamfer: the faces of edge " + s.EdgeText(edge) + " meet at no angle a chamfer can cut");
            const Vector3 footA = mid + Normalized(at.ball.OnA(centre->x) - mid) * dA, footB = mid + Normalized(at.ball.OnB(centre->x) - mid) * dB;
            const double ra = Norm(frame.ToHV(footA)), rb = Norm(frame.ToHV(footB)), ha = frame.Height(footA), hb = frame.Height(footB);
            if (!(ra != rb) || !(ha != hb))
                return CurvedChamferChain(s, edge, chain, at, dA, dB);
            // the generating line through the two circles' points meets the axis at the tip; the cone opens where the radius grows
            const double tip = ha - ra * (hb - ha) / (rb - ra), open = (hb - ha) * (rb - ra) > 0.0 ? 1.0 : -1.0;
            const SurfaceMap face = ConeMap{AxisSystem(frame.Origin() + frame.Normal() * tip, frame.Normal() * open, frame.XDirection()),
                                            std::atan(std::abs(rb - ra) / std::abs(hb - ha)), std::numbers::pi};
            const double towardsStart = PositiveAngleOf(frame.ToHV(s.Vertices()[chain.vertices.front()].point)) < std::numbers::pi ? -1.0 : 1.0;
            const auto carrier = [&](double radius) { return SurfaceMap(CylinderMap{frame, radius}); };
            const Vector3 onFace = (footA + footB) * 0.5;
            const bool isAway = Dot(Normal(face, ToUV(face, onFace)), mid - onFace) > 0.0;
            // the copies taken next to the chain's middle, on the border circle on the first face there: every point of the
            // chain lies within half a turn of it
            const Vertex middle = ToUV(face, frame.Origin() + toMiddle * ra + frame.Normal() * ha);
            return {edge, chain, at, {CircleContact{carrier(ra), ha, towardsStart}, CircleContact{carrier(rb), hb, towardsStart}}, face, nullptr, middle, isAway, true};
        }


        // the cone's seam the generating line through the vertex's two border points, at both ends of the sector: its frame
        // turned so that the vertex lies at the window's border
        Shape3d ClosedChamfered(const Shape3d &s, uint32_t edge, const Chain &chain, const ssi::EdgeBall &at, double dA, double dB) {
            const Edge3d &rim = s.Edges()[edge];
            const Vector3 corner = s.Vertices()[rim.start].point;
            const std::optional<ssi::CutPoint> centre = at.ball.CentreNear(corner, OnCurve(rim, 1.0 / 64.0) - corner);
            const std::optional<TorusMap> about = centre ? at.ball.TorusAt(centre->x) : std::nullopt;
            if (!about || at.ball.CommonDirection() || ChamfersByBorders())
                return ClosedCurvedChamfered(s, edge, chain, at, dA, dB);
            const Vector3 axis = about->frame.Normal(), out = about->frame.ToXYZ(about->frame.ToHV(corner)) - about->frame.Origin();
            const AxisSystem frame(about->frame.Origin(), axis, out);
            const Vector3 footA = corner + Normalized(at.ball.OnA(centre->x) - corner) * dA, footB = corner + Normalized(at.ball.OnB(centre->x) - corner) * dB;
            const double ra = Norm(frame.ToHV(footA)), rb = Norm(frame.ToHV(footB)), ha = frame.Height(footA), hb = frame.Height(footB);
            if (!(ra != rb) || !(ha != hb))
                return ClosedCurvedChamfered(s, edge, chain, at, dA, dB);
            const double tip = ha - ra * (hb - ha) / (rb - ra), open = (hb - ha) * (rb - ra) > 0.0 ? 1.0 : -1.0;
            // the vertex at the angle 0, the window from 0 to a full turn: its middle half a turn on
            const SurfaceMap cone = ConeMap{AxisSystem(frame.Origin() + axis * tip, axis * open, frame.XDirection()), std::atan(std::abs(rb - ra) / std::abs(hb - ha)),
                                            std::numbers::pi};
            const std::array<CircleContact, 2> circles{CircleContact{CylinderMap{frame, ra}, ha, -1.0}, CircleContact{CylinderMap{frame, rb}, hb, -1.0}};
            std::vector<FaceCurve> drawn;
            for (size_t side = 0; side < 2; ++side) {
                const uint32_t f = side == 0 ? at.a : at.b;
                const std::optional<Edge> circle = circles[side].ClosedPictureOn(s.Faces()[f], side == 0 ? footA : footB);
                if (!circle)
                    throw std::invalid_argument("Chamfer: the border on face " + std::to_string(f) + " could not be drawn (edge " + s.EdgeText(edge) + ")");
                drawn.push_back({f, *circle, FaceCurve::Kind::Drawn});
            }
            Shape3d cut = s;
            const std::vector<uint32_t> made = cut.Imprint(drawn);
            if (made.size() != 2 || std::any_of(chain.edges.begin(), chain.edges.end(), [&](uint32_t e) {
                    return cut.Edges().size() <= e || !(cut.Vertices()[cut.Edges()[e].start].point == s.Vertices()[s.Edges()[e].start].point);
                }))
                throw std::invalid_argument("Chamfer: the border circles of edge " + s.EdgeText(edge) + " did not cut its two faces as two strips");
            std::vector<bool> isDropped(cut.Faces().size(), false);
            for (const uint32_t e : chain.edges)
                for (const uint32_t f : cut.Edges()[e].faces)
                    isDropped[f] = true;
            Shape3dBuilder builder(cut, "Chamfer", isDropped, cut.Sources(0));
            const uint32_t face = (uint32_t)std::count(isDropped.begin(), isDropped.end(), false);
            // a border's ends in the copies at the window's two borders: next to its point just after its start, just before
            // its end
            std::vector<Shape3dBuilder::Picture> pictures;
            std::array<std::array<Vertex, 2>, 2> ends;
            std::array<uint32_t, 2> vertexOf{};
            for (size_t k = 0; k < 2; ++k) {
                const Edge3d &e = cut.Edges()[made[k]];
                const Vertex from = NearestCopy(cone, cut.Vertices()[e.start].point, ToUV(cone, OnCurve(e, 1.0 / 64.0)));
                const Vertex to = NearestCopy(cone, cut.Vertices()[e.end].point, ToUV(cone, OnCurve(e, 63.0 / 64.0)));
                pictures.push_back({Arc(from, to, Vertex{}, Cross(from, ToUV(cone, OnCurve(e, 0.5))) > 0.0), made[k], e.start, e.end});
                ends[k] = {from, to};
                vertexOf[k] = e.start;
            }
            const uint32_t seam = builder.AddEdge(vertexOf[0], vertexOf[1], face);
            // the seam at each border of the window: the second circle's end nearest each end of the first's
            for (const Vertex &a : ends[0]) {
                const Vertex &b = Norm(ends[1][0] - a) < Norm(ends[1][1] - a) ? ends[1][0] : ends[1][1];
                pictures.push_back({Line(a, b), seam, vertexOf[0], vertexOf[1]});
            }
            builder.AddFace(cone, std::move(pictures));
            const Vector3 onFace = (footA + footB) * 0.5;
            const bool isAway = Dot(Normal(cone, ToUV(cone, onFace)), corner - onFace) > 0.0;
            builder.AddShell(Shell3d{{{face, at.isOuter != isAway}}});
            FaceSources sources;
            Shape3d result = builder.Build(nullptr, &sources);
            result.Assemble();
            result.TakeSolidProps(sources);
            if (const std::vector<std::string> problems = result.Check(); !problems.empty())
                throw std::invalid_argument("Chamfer: lengths " + NumberText(dA) + " and " + NumberText(dB) + " give no valid solid (" + problems.front() + ")");
            return result;
        }

    }

    namespace {

        // d on an edge's first face, d2 on the other, the side carried along the chain. dFaces: an edge of a later round, the face that takes d (on the surface of
        // the face that took it before the earlier round)
        Shape3d ChamferedAvoiding(const Shape3d &s, const std::vector<uint32_t> &edges, double d, double d2, const Avoided &avoided,
                                  const std::map<uint32_t, uint32_t> &dFaces = {}) {
            if (!(d > 0.0) || !(d2 > 0.0))
                throw std::invalid_argument("Chamfer: the lengths must be positive, not " + NumberText(d) + " and " + NumberText(d2));
            std::vector<ChainFillet> chains;
            std::vector<uint32_t> dFaceOf;
            std::vector<bool> isTaken(s.Edges().size(), false);
            std::set<uint32_t> joints;
            for (const uint32_t edge : edges) {
                if (edge >= s.Edges().size())
                    throw std::invalid_argument("Chamfer: the shape has no edge " + std::to_string(edge));
                if (isTaken[edge])
                    continue;
                const ssi::EdgeBall at = BallOf(s, edge, std::max(d, d2), "Chamfer");
                if (ssi::IsOnOneSurface(s.Faces()[at.a], s.Faces()[at.b]))
                    throw std::invalid_argument("Chamfer: edge " + s.EdgeText(edge) + " lies between two faces of one surface: there is no corner to cut");
                const std::vector<Stretch> stretches = TangentStretchesOf(s, edge, at, std::max(d, d2), avoided, isTaken, joints, "Chamfer");
                if (stretches.size() == 1 && stretches.front().chain.isClosed) {
                    return RestAfterClosed(s, ClosedChamfered(s, edge, stretches.front().chain, at, at.a < at.b ? d : d2, at.a < at.b ? d2 : d), edges, stretches.front().chain.edges,
                                           std::max(d, d2), "Chamfer", avoided,
                                           [&](const Shape3d &x, const std::vector<uint32_t> &e, const Avoided &avoid) { return ChamferedAvoiding(x, e, d, d2, avoid); });
                }
                const auto given = dFaces.find(edge);
                const bool isDOnA = given == dFaces.end() ? at.a < at.b : given->second == at.a;
                const double dA = isDOnA ? d : d2, dB = isDOnA ? d2 : d;
                for (const Stretch &x : stretches) {
                    const double onA = x.isFlipped ? dB : dA, onB = x.isFlipped ? dA : dB;
                    chains.push_back(ChamferChain(s, x.edge, x.chain, x.at, x.at.a < x.at.b ? onA : onB, x.at.a < x.at.b ? onB : onA));
                    dFaceOf.push_back(onA == d ? x.at.a : x.at.b);
                }
            }
            return InRounds(s, chains, std::max(d, d2), joints, Setbacks{}, avoided,
                            [&](const Shape3d &x, const std::vector<uint32_t> &e, const Avoided &avoid, const std::vector<size_t> &from) {
                                std::map<uint32_t, uint32_t> later;
                                for (size_t k = 0; k < e.size() && d != d2; ++k) {
                                    const Face3d &before = s.Faces()[dFaceOf[from[k]]];
                                    for (const uint32_t f : x.Edges()[e[k]].faces)
                                        if (ssi::IsOnOneSurface(x.Faces()[f], before))
                                            later[e[k]] = f;
                                    if (!later.count(e[k]))
                                        throw std::invalid_argument("Chamfer: the face taking length " + NumberText(d) + " at edge " + x.EdgeText(e[k]) + " was lost in the earlier chamfer");
                                }
                                return ChamferedAvoiding(x, e, d, d2, avoid, later);
                            });
        }

        // a corner's patch and a joint's transition meet the circular fillet; the G2 ones are tasks 0601 and 0602
        void RefuseCurvatureCorners(const Shape3d &s, const std::vector<ChainFillet> &chains, const std::set<uint32_t> &joints, const Setbacks &setbacks) {
            if (!joints.empty())
                throw std::invalid_argument("Fillet: continuity = px.Curvature: the tangent chain turns into another face at " + PointText(s.Vertices()[*joints.begin()].point) +
                                            ", where a face's normal curvature may jump: not built yet; fillet the pieces one at a time, or use px.Tangent");
            if (!setbacks.empty())
                throw std::invalid_argument("Fillet: continuity = px.Curvature: a setback corner is not built yet; use px.Tangent");
            std::set<uint32_t> ends;
            for (const ChainFillet &c : chains)
                for (const uint32_t v : {c.chain.vertices.front(), c.chain.vertices.back()})
                    if (!ends.insert(v).second)
                        throw std::invalid_argument("Fillet: continuity = px.Curvature: rounded edges meet at " + PointText(s.Vertices()[v].point) +
                                                    ": a corner is not built yet; fillet one edge at a time, or use px.Tangent");
        }

        Shape3d FilletedAvoiding(const Shape3d &s, const std::vector<uint32_t> &edges, double r, const Avoided &avoided, const Setbacks &setbacks,
                                 bool isCurvature) {
            std::vector<ChainFillet> chains;
            std::vector<bool> isTaken(s.Edges().size(), false);
            std::set<uint32_t> joints;
            for (const uint32_t edge : edges) {
                if (edge >= s.Edges().size())
                    throw std::invalid_argument("Fillet: the shape has no edge " + std::to_string(edge));
                if (isTaken[edge])
                    continue;
                const ssi::EdgeBall at = BallOf(s, edge, r, "Fillet");
                if (ssi::IsOnOneSurface(s.Faces()[at.a], s.Faces()[at.b]))
                    throw std::invalid_argument("Fillet: edge " + s.EdgeText(edge) + " lies between two faces of one surface: there is no corner to round");
                const std::vector<Stretch> stretches = TangentStretchesOf(s, edge, at, r, avoided, isTaken, joints, "Fillet");
                if (stretches.size() == 1 && stretches.front().chain.isClosed) {
                    if (!setbacks.empty())
                        throw std::invalid_argument("Fillet: edge " + s.EdgeText(edge) + " closes on itself: it has no corner to take a setback");
                    return RestAfterClosed(s, ClosedFilleted(s, edge, stretches.front().chain, r, at, isCurvature), edges, stretches.front().chain.edges, r, "Fillet", avoided,
                                           [&](const Shape3d &x, const std::vector<uint32_t> &e, const Avoided &avoid) {
                                               return FilletedAvoiding(x, e, r, avoid, Setbacks{}, isCurvature);
                                           });
                }
                for (const Stretch &x : stretches)
                    chains.push_back(isCurvature ? CurvatureChain(s, ChainOf(s, x.edge, x.chain, r, x.at)) : ChainOf(s, x.edge, x.chain, r, x.at));
            }
            if (isCurvature)
                RefuseCurvatureCorners(s, chains, joints, setbacks);
            return InRounds(s, chains, r, joints, setbacks, avoided, [&](const Shape3d &x, const std::vector<uint32_t> &e, const Avoided &avoid, const std::vector<size_t> &) {
                return FilletedAvoiding(x, e, r, avoid, Setbacks{}, isCurvature);
            });
        }

    }

    Shape3d Chamfered(const Shape3d &s, const std::vector<uint32_t> &edges, double d, double d2) {
        s.RefuseInner("Chamfer");
        if (edges.empty())
            throw std::invalid_argument("Chamfer: no edge given");
        // the steps a chamfer shares with the fillet name the fillet
        try {
            return ChamferedAvoiding(s, edges, d, d2, Avoided{std::vector<bool>(s.Faces().size(), false), {}});
        } catch (const std::invalid_argument &x) {
            const std::string message = x.what();
            throw std::invalid_argument(message.starts_with("Fillet: ") ? "Chamfer: " + message.substr(8) : message);
        }
    }

    bool &MitresSingleChains() {
        static bool isOn = false;
        return isOn;
    }

    bool &ChamfersByBorders() {
        static bool isOn = false;
        return isOn;
    }

    // the material's angle at the edge's start, theta, from the faces' outward normals; the cut-off triangle's sides by
    // the law of sines: d2 = d sin(a) / sin(theta + a). A changing angle: the length at sixteenths of the edge further from
    // the start's than the fit of 5e-8
    double ChamferLength(const Shape3d &s, uint32_t edge, double d, double degrees) {
        const ssi::EdgeSide side = ssi::SideOfEdge(s, edge);
        const Edge3d &e = s.Edges()[edge];
        const Face3d &a = s.Faces()[e.faces[0]], &b = s.Faces()[e.faces[1]];
        const auto lengthAt = [&](const Vector3 &at) {
            const Vector3 na = a.NormalAt(a.UVOf(at)) * (side.isReversedA ? -1.0 : 1.0), nb = b.NormalAt(b.UVOf(at)) * (side.isReversedB ? -1.0 : 1.0);
            const double between = std::acos(std::clamp(Dot(na, nb) / (Norm(na) * Norm(nb)), -1.0, 1.0));
            const double theta = side.isOuter ? std::numbers::pi - between : std::numbers::pi + between, alpha = degrees * std::numbers::pi / 180.0;
            if (!(theta + alpha < std::numbers::pi))
                throw std::invalid_argument("Chamfer: angle = " + NumberText(degrees) + " does not fit the faces' angle at edge " + s.EdgeText(edge));
            return d * std::sin(alpha) / std::sin(theta + alpha);
        };
        const double length = lengthAt(s.Vertices()[e.start].point);
        for (int k = 1; k < 16; ++k)
            if (!(std::abs(lengthAt(OnCurve(e, (double)k / 16.0)) - length) <= 5e-8))
                throw std::invalid_argument("Chamfer: angle = " + NumberText(degrees) + ": the faces of edge " + s.EdgeText(edge) +
                                            " meet at a changing angle, so the length on the second one changes along it: not built yet; give d2=");
        return length;
    }

    Shape3d Filleted(const Shape3d &s, const std::vector<uint32_t> &edges, double r) { return Filleted(s, edges, r, Setbacks{}); }

    Shape3d Filleted(const Shape3d &s, const std::vector<uint32_t> &edges, double r, const Setbacks &setbacks) {
        return Filleted(s, edges, r, setbacks, Continuity::Tangent);
    }

    Shape3d Filleted(const Shape3d &s, const std::vector<uint32_t> &edges, double r, const Setbacks &setbacks, Continuity continuity) {
        s.RefuseInner("Fillet");
        if (edges.empty())
            throw std::invalid_argument("Fillet: no edge given");
        return FilletedAvoiding(s, edges, r, Avoided{std::vector<bool>(s.Faces().size(), false), {}}, setbacks, continuity == Continuity::Curvature);
    }

    Shape3d Filleted(const Shape3d &s, uint32_t edge, double r) { return Filleted(s, std::vector<uint32_t>{edge}, r); }

}
