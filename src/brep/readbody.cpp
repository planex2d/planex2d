// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/readbody.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <variant>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/edge3d.hpp"
#include "planex/brep/edgereader.hpp"
#include "planex/brep/facereader.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/core/bbox.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/timer.hpp"

namespace planex2d {

    namespace {

        class BodyReader {
            private:
                // where an edge is drawn: the face, the picture's place among the face's, the file's own picture where it is taken
                struct Seen {
                    uint32_t face = 0;
                    size_t picture = 0;
                    std::optional<Edge> stored;
                };

                const ReadBody &body;
                std::string call;
                std::vector<FaceReader> readers;
                std::vector<std::vector<uint32_t>> vertexFaces, edgeFaces;
                std::vector<bool> isSingular;
                std::vector<Vector3> points;
                std::vector<std::optional<uint32_t>> linkOf;
                std::vector<std::vector<Shape3dBuilder::Picture>> pictures;
                std::vector<std::vector<Seen>> seen;
                Shape3dBuilder builder;

                std::vector<const SurfaceMap *> MapsOf(const std::vector<uint32_t> &faces) const;
                void FindFaces();
                void PlaceVertices();
                void AddEdges();
                std::vector<Vertex> CornersOf(uint32_t face, const std::vector<ReadUse> &loop, std::vector<Vertex> &turned) const;
                std::vector<Vertex> TurnsInside(uint32_t face) const;
                std::vector<std::array<Vertex, 2>> WalkedEnds(uint32_t face, const std::vector<ReadUse> &loop, const Vertex &turned) const;
                void RefuseOpen(uint32_t face, const std::vector<ReadUse> &loop) const;
                void DrawLoop(uint32_t face, const std::vector<ReadUse> &loop, const Vertex &inside);
                void DrawEdges();
                OrientedFace UseOf(const ReadFaceUse &u) const { return {u.face, u.isReversed != readers[u.face].IsFlipped()}; }
                void AddShells(Shape3d &out) const;

            public:
                BodyReader(const ReadBody &body, const std::string &call);
                Shape3d Read();
        };

        BodyReader::BodyReader(const ReadBody &body, const std::string &call)
            : body(body), call(call), vertexFaces(body.vertices.size()), edgeFaces(body.edges.size()), isSingular(body.vertices.size(), false), points(body.vertices.size()),
              linkOf(body.edges.size()), pictures(body.faces.size()), seen(body.edges.size()), builder(call) {
            readers.reserve(body.faces.size());
            for (size_t f = 0; f < body.faces.size(); ++f)
                readers.emplace_back(body, body.faces[f], call + ": face " + std::to_string(f));
            FindFaces();
        }

        std::vector<const SurfaceMap *> BodyReader::MapsOf(const std::vector<uint32_t> &faces) const {
            std::vector<const SurfaceMap *> out;
            for (const uint32_t f : faces)
                out.push_back(&readers[f].Map());
            return out;
        }

        void BodyReader::FindFaces() {
            const auto add = [](std::vector<uint32_t> &on, uint32_t f) {
                if (on.empty() || on.back() != f)
                    on.push_back(f);
            };
            for (uint32_t f = 0; f < (uint32_t)body.faces.size(); ++f)
                for (const std::vector<ReadUse> &loop : body.faces[f].loops)
                    for (const ReadUse &u : loop) {
                        add(edgeFaces[u.edge], f);
                        add(vertexFaces[body.edges[u.edge].start], f);
                        add(vertexFaces[body.edges[u.edge].end], f);
                    }
        }

        // a pole's vertex is its surface's pole. An edge without a curve elsewhere (OCC's reader puts one in where two of a face's pictures
        // miss each other) is none: its neighbours meet in its vertex
        // the surfaces' crossing nearest the file's point p; where that leaves p's tube the point where they touch, if it is the
        // nearer one and on all of them within the tube: beside it the crossing is known along the touching sides only to
        // the root of the file's error
        Vector3 CornerOf(const std::vector<const SurfaceMap *> &maps, const Vector3 &p) {
            const Vector3 crossing = Snapped(maps, p);
            if (maps.size() < 2 || Norm(crossing - p) <= fileTube)
                return crossing;
            Vector3 best = crossing;
            for (const std::optional<Vector3> &touching : {TouchingLinePoint(maps, p), maps.size() < 3 ? std::nullopt : TouchingPoint(maps, p, crossing)})
                if (touching && Norm(*touching - p) < Norm(best - p) &&
                    std::ranges::all_of(maps, [&](const SurfaceMap *m) { return Norm(ToXYZ(*m, ToUV(*m, *touching)) - *touching) <= fileTube; }))
                    best = *touching;
            return best;
        }

        void BodyReader::PlaceVertices() {
            for (size_t k = 0; k < body.edges.size(); ++k)
                if (const ReadEdge &e = body.edges[k]; e.isPole && !edgeFaces[k].empty()) {
                    const FaceReader &reader = readers[edgeFaces[k].front()];
                    const ReadVertex &given = body.vertices[e.start];
                    const Vector3 pole = reader.SingularPoint(given.point);
                    if (Norm(pole - given.point) > std::max(given.tolerance, fileTube))
                        continue;
                    isSingular[e.start] = true;
                    points[e.start] = pole;
                }
            for (uint32_t v = 0; v < (uint32_t)body.vertices.size(); ++v)
                for (const uint32_t f : vertexFaces[v])
                    if (!isSingular[v] && !body.faces[f].HasPictures())
                        if (const std::optional<FaceReader::Pole> pole = readers[f].PoleAt(body.vertices[v].point)) {
                            isSingular[v] = true;
                            points[v] = pole->point;
                        }
            for (size_t v = 0; v < body.vertices.size(); ++v) {
                const ReadVertex &given = body.vertices[v];
                if (!isSingular[v])
                    points[v] = CornerOf(MapsOf(vertexFaces[v]), given.point);
                builder.AddVertex(points[v], given.props, std::min(given.tolerance, fileTube));
            }
        }

        void BodyReader::AddEdges() {
            for (size_t k = 0; k < body.edges.size(); ++k) {
                const ReadEdge &e = body.edges[k];
                if (e.isPole)
                    continue;
                if (edgeFaces[k].empty()) {
                    builder.AddFreeEdge(Edge3d{EdgeReader(e.curve, points[e.start], points[e.end], {}, 0.0).FreeCurve(), e.start, e.end, {}, e.props, std::min(e.tolerance, fileTube)});
                    continue;
                }
                const uint32_t creator = *std::min_element(edgeFaces[k].begin(), edgeFaces[k].end(), [&](uint32_t f, uint32_t g) {
                    return std::pair{CreatorRank(readers[f].Map()), f} < std::pair{CreatorRank(readers[g].Map()), g};
                });
                linkOf[k] = builder.AddEdge(e.start, e.end, creator, e.props, std::min(e.tolerance, fileTube));
            }
        }

        // the (u, v) of the corner each use starts at; turned: per use the whole turns its own picture is moved by, where a
        // picture starts a turn from where the one before it ends
        std::vector<Vertex> BodyReader::CornersOf(uint32_t face, const std::vector<ReadUse> &loop, std::vector<Vertex> &turned) const {
            const FaceReader &reader = readers[face];
            const size_t n = loop.size();
            std::vector<Vertex> corner(n);
            for (size_t k = 1; k < n && !std::holds_alternative<ConeMap>(reader.Map()) && !isSingular[loop[k].corner]; ++k) {
                const ReadUse &in = loop[k], &out = loop[k - 1];
                const Vertex ends = reader.UV(out.picture->at[out.isReversed ? 0 : 2]), starts = reader.UV(in.picture->at[in.isReversed ? 2 : 0]);
                turned[k] = turned[k - 1] + (NearestCopy(reader.Map(), starts, ends) - starts);
            }
            const auto realEdgeAt = [&](size_t c) { return body.edges[loop[c].edge].isPole ? loop[(c + n - 1) % n].edge : loop[c].edge; };
            for (size_t k = 0; k < n; ++k) {
                const ReadUse &in = loop[k], &out = loop[(k + n - 1) % n];
                const uint32_t v = in.corner;
                const Vertex starts = in.picture->at[in.isReversed ? 2 : 0], ends = out.picture->at[out.isReversed ? 0 : 2];
                const Vertex near = turned[k] == turned[(k + n - 1) % n] ? reader.UV((starts + ends) * 0.5) + turned[k] : reader.UV(starts) + turned[k];
                corner[k] = reader.Corner(points[v], near, isSingular[v]);
                // a vertex met again round the face (across a seam) is the first corner moved by whole turns: read from
                // the file's own numbers the two are a turn apart only to their digits. A cone's turn is no translation. A
                // pole is every u: there only the same edge's other use (a seam's) is a turned copy
                for (size_t m = 0; m < k && !std::holds_alternative<ConeMap>(reader.Map()); ++m)
                    if (loop[m].corner == v) {
                        const Vertex turned = NearestCopy(reader.Map(), corner[m], corner[k]);
                        if (!isSingular[v] || (turned != corner[m] && realEdgeAt(m) == realEdgeAt(k)))
                            corner[k] = turned;
                        break;
                    }
            }
            return corner;
        }

        // per loop the whole turns that bring it inside the face's outer one (the widest): a loop alone is walked in whichever copy of the
        // closed surface it is first read in. The copy most of its points lie inside with
        std::vector<Vertex> BodyReader::TurnsInside(uint32_t face) const {
            const std::vector<std::vector<ReadUse>> &loops = body.faces[face].loops;
            std::vector<Vertex> out(loops.size());
            const std::array<double, 2> turns = readers[face].Turns();
            if (loops.size() < 2 || body.faces[face].HasPictures() || (turns[0] == 0.0 && turns[1] == 0.0))
                return out;
            std::vector<std::vector<Vertex>> points;
            std::vector<BBox> boxes(loops.size());
            for (size_t l = 0; l < loops.size(); ++l) {
                points.emplace_back();
                for (const std::vector<Vertex> &w : readers[face].Walked(loops[l]))
                    points.back().insert(points.back().end(), w.begin(), w.end());
                for (const Vertex &p : points.back())
                    boxes[l].Grow(p);
            }
            const auto widthOf = [&](size_t l) { return (boxes[l].x1 - boxes[l].x0) * (boxes[l].y1 - boxes[l].y0); };
            size_t outer = 0;
            for (size_t l = 1; l < loops.size(); ++l)
                outer = widthOf(l) > widthOf(outer) ? l : outer;
            const std::vector<Vertex> &outline = points[outer];
            const auto isInside = [&](const Vertex &p) {
                bool isIn = false;
                for (size_t k = 0; k < outline.size(); ++k) {
                    const Vertex &a = outline[k], &b = outline[(k + 1) % outline.size()];
                    if ((a.y > p.y) != (b.y > p.y) && p.x < a.x + (b.x - a.x) * (p.y - a.y) / (b.y - a.y))
                        isIn = !isIn;
                }
                return isIn;
            };
            for (size_t l = 0; l < loops.size(); ++l) {
                if (l == outer)
                    continue;
                const Vertex off = boxes[outer].Center() - boxes[l].Center();
                const Vertex near{turns[0] > 0.0 ? std::round(off.x / turns[0]) : 0.0, turns[1] > 0.0 ? std::round(off.y / turns[1]) : 0.0};
                std::ptrdiff_t most = -1;
                for (const double i : {0.0, -1.0, 1.0})
                    for (const double j : {0.0, -1.0, 1.0}) {
                        const Vertex turned{(near.x + i) * turns[0], (near.y + j) * turns[1]};
                        const std::ptrdiff_t count = std::ranges::count_if(points[l], [&](const Vertex &p) { return isInside(p + turned); });
                        if (count > most) {
                            most = count;
                            out[l] = turned;
                        }
                    }
            }
            return out;
        }

        // per use the (u, v) it starts and ends at, as the loop runs: the walk's copy of the corner's exact point. A vertex met again is
        // the first copy moved by whole turns, exactly
        std::vector<std::array<Vertex, 2>> BodyReader::WalkedEnds(uint32_t face, const std::vector<ReadUse> &loop, const Vertex &turned) const {
            const FaceReader &reader = readers[face];
            const std::array<double, 2> turns = reader.Turns();
            const std::vector<std::vector<Vertex>> walk = reader.Walked(loop);
            std::vector<std::pair<uint32_t, Vertex>> met;
            const auto exact = [&](uint32_t v, const Vertex &w) {
                if (reader.PoleAt(points[v]))
                    return w;
                const auto first = std::ranges::find(met, v, &std::pair<uint32_t, Vertex>::first);
                if (first == met.end()) {
                    met.emplace_back(v, reader.Unrolled(points[v], w));
                    return met.back().second;
                }
                const auto turned = [](double from, double near, double turn) { return turn == 0.0 ? from : from + turn * std::round((near - from) / turn); };
                return Vertex{turned(first->second.x, w.x, turns[0]), turned(first->second.y, w.y, turns[1])};
            };
            std::vector<std::array<Vertex, 2>> ends(loop.size());
            for (size_t k = 0; k < loop.size(); ++k) {
                if (walk[k].empty())
                    continue;
                const ReadEdge &e = body.edges[loop[k].edge];
                ends[k] = {exact(loop[k].corner, walk[k].front()), exact(loop[k].isReversed ? e.start : e.end, walk[k].back())};
            }
            for (size_t k = 0; k < loop.size(); ++k)
                if (!walk[k].empty()) {
                    size_t next = (k + 1) % loop.size();
                    while (walk[next].empty())
                        next = (next + 1) % loop.size();
                    if (reader.PoleAt(points[loop[next].corner]))
                        continue;
                    // the next edge's corner, where a file's two edges end a gap apart as well
                    const Vertex off = ends[k][1] - ends[next][0];
                    if ((turns[0] > 0.0 && std::abs(off.x) > 0.25 * turns[0]) || (turns[1] > 0.0 && std::abs(off.y) > 0.25 * turns[1]))
                        throw std::invalid_argument(call + ": face " + std::to_string(face) + ": its outline does not close, at " + PointText(points[loop[next].corner]));
                    ends[k][1] = ends[next][0];
                }
            for (std::array<Vertex, 2> &e : ends)
                e = {reader.Rolled(e[0] + turned), reader.Rolled(e[1] + turned)};
            return ends;
        }

        void BodyReader::RefuseOpen(uint32_t face, const std::vector<ReadUse> &loop) const {
            for (size_t k = 0; k < loop.size(); ++k) {
                const ReadEdge &e = body.edges[loop[k].edge];
                if (const uint32_t end = loop[k].isReversed ? e.start : e.end; !body.IsOnePlace(end, loop[(k + 1) % loop.size()].corner))
                    throw std::invalid_argument(call + ": face " + std::to_string(face) + ": its outline does not close, at " + PointText(body.vertices[end].point));
            }
        }

        // each edge a line between its corners first; its course needs all its faces' corners (`DrawEdges`). Without pictures the
        // file's poles are left out and a line is put in where the outline passes one
        void BodyReader::DrawLoop(uint32_t face, const std::vector<ReadUse> &loop, const Vertex &inside) {
            RefuseOpen(face, loop);
            const size_t n = loop.size();
            const bool hasPictures = body.faces[face].HasPictures();
            std::vector<Vertex> turned(n);
            std::vector<std::array<Vertex, 2>> ends(n);
            if (hasPictures) {
                const std::vector<Vertex> corner = CornersOf(face, loop, turned);
                for (size_t k = 0; k < n; ++k)
                    ends[k] = {corner[k], corner[(k + 1) % n]};
            } else
                ends = WalkedEnds(face, loop, inside);
            for (size_t k = 0; k < n; ++k) {
                const ReadUse &u = loop[k];
                const ReadEdge &e = body.edges[u.edge];
                if (!hasPictures && e.isPole)
                    continue;
                const Vertex &from = ends[k][u.isReversed ? 1 : 0], &to = ends[k][u.isReversed ? 0 : 1];
                if (e.isPole) {
                    if (from != to)
                        pictures[face].push_back({Line(from, to), std::nullopt, e.start, e.end});
                    continue;
                }
                const bool isBesideBSpline = std::ranges::any_of(edgeFaces[u.edge], [&](uint32_t f) {
                    return std::holds_alternative<BSplineMap>(readers[f].Map()) || std::holds_alternative<OffsetMap>(readers[f].Map());
                });
                seen[u.edge].push_back({face, pictures[face].size(),
                                        u.picture ? readers[face].StoredPicture(*u.picture, turned[k], from, to, isBesideBSpline, call + ": face " + std::to_string(face) + ", edge " + std::to_string(u.edge))
                                                  : readers[face].LaidPicture(e.curve, from, to)});
                pictures[face].push_back({Line(from, to), linkOf[u.edge], e.start, e.end});
                if (hasPictures)
                    continue;
                size_t next = (k + 1) % n;
                while (body.edges[loop[next].edge].isPole)
                    next = (next + 1) % n;
                if (const uint32_t v = loop[next].corner; ends[k][1] != ends[next][0])
                    pictures[face].push_back({Line(ends[k][1], ends[next][0]), std::nullopt, v, v});
            }
        }

        void BodyReader::DrawEdges() {
            for (size_t k = 0; k < body.edges.size(); ++k) {
                if (!linkOf[k])
                    continue;
                std::vector<EdgeReader::Use> uses;
                for (Seen &x : seen[k]) {
                    const Edge &line = pictures[x.face][x.picture].edge;
                    uses.push_back({&readers[x.face].Map(), StartOf(line), EndOf(line), std::move(x.stored)});
                }
                const EdgeReader reader(body.edges[k].curve, points[body.edges[k].start], points[body.edges[k].end], MapsOf(edgeFaces[k]), std::max(body.edges[k].tolerance, fileTube));
                const std::vector<Edge> courses = reader.Pictures(uses, call + ": edge " + std::to_string(k));
                for (size_t u = 0; u < uses.size(); ++u)
                    pictures[seen[k][u].face][seen[k][u].picture].edge = courses[u];
            }
        }

        // a file's faces face out of their solid: a void's shell, each but the one whose box holds the others, is turned
        void BodyReader::AddShells(Shape3d &out) const {
            std::vector<Shell3d> made(body.shells.size());
            for (size_t h = 0; h < made.size(); ++h)
                for (const ReadFaceUse &u : body.shells[h])
                    made[h].faces.push_back(UseOf(u));
            std::vector<Solid3d> solids;
            for (const ReadSolid &given : body.solids) {
                std::vector<BBox3> boxes;
                for (const uint32_t h : given.shells)
                    boxes.push_back(made[h].Box(out));
                Solid3d solid;
                for (size_t k = 0; k < given.shells.size(); ++k) {
                    const uint32_t h = given.shells[k];
                    const bool isOuter = std::all_of(boxes.begin(), boxes.end(), [&](const BBox3 &b) { return boxes[k].Holds(b); });
                    if (!isOuter)
                        for (OrientedFace &o : made[h].faces)
                            o.isReversed = !o.isReversed;
                    solid.shells.insert(isOuter ? solid.shells.begin() : solid.shells.end(), OrientedShell{h, !isOuter});
                }
                if (given.isMirrored && !solid.shells.empty() && made[solid.shells.front().shell].SignedVolume(out) < 0.0)
                    for (const OrientedShell &l : solid.shells)
                        for (OrientedFace &o : made[l.shell].faces)
                            o.isReversed = !o.isReversed;
                solids.push_back(std::move(solid));
            }
            for (Shell3d &shell : made)
                out.AddShell(std::move(shell));
            for (const ReadFaceUse &u : body.looseFaces)
                out.AddShell(Shell3d{{UseOf(u)}});
            for (Solid3d &solid : solids)
                out.AddSolid(std::move(solid));
        }

        // a file holds the line where a solid meets itself without thickness as one edge of four uses; none where two shells
        // hold one face, glued solids: such an edge is theirs together
        bool IsMeetingItself(const Shape3d &s) {
            std::vector<char> isHeld(s.Faces().size());
            bool isMeeting = false;
            for (const Shell3d &shell : s.Shells()) {
                for (const OrientedFace &o : shell.faces)
                    if (std::exchange(isHeld[o.face], 1))
                        return false;
                isMeeting = isMeeting || std::ranges::any_of(s.EdgeUses(shell), [](const auto &uses) { return uses.second.size() > 2; });
            }
            return isMeeting;
        }

        Shape3d BodyReader::Read() {
            PlaceVertices();
            AddEdges();
            for (uint32_t f = 0; f < (uint32_t)body.faces.size(); ++f) {
                const std::vector<Vertex> inside = TurnsInside(f);
                for (size_t l = 0; l < body.faces[f].loops.size(); ++l)
                    DrawLoop(f, body.faces[f].loops[l], inside[l]);
            }
            DrawEdges();
            for (size_t f = 0; f < body.faces.size(); ++f)
                builder.AddFace(readers[f].Map(), std::move(pictures[f]), body.faces[f].props, {}, std::min(body.faces[f].tolerance, fileTube));
            builder.Clean();
            Shape3d out = builder.Build();
            AddShells(out);
            if (IsMeetingItself(out))
                out = Separated(out, call);
            if (const std::vector<std::string> problems = out.Check(); !problems.empty()) {
                std::string text;
                for (const std::string &p : problems)
                    text += (text.empty() ? "" : "; ") + p;
                throw std::invalid_argument(call + ": the shells are not valid: " + text);
            }
            for (uint32_t k = 0; k < (uint32_t)body.solids.size(); ++k)
                out.SetSolidProps(k, body.solids[k].props);
            return out;
        }

    }

    Vector3 ReadCurve::At(double t) const {
        switch (kind) {
            case Kind::Line:
                return frame.origin + frame.x * t;
            case Kind::Circle:
                return frame.origin + (frame.x * std::cos(t) + frame.y * std::sin(t)) * radius;
            case Kind::Ellipse:
                return frame.origin + frame.x * (radius * std::cos(t)) + frame.y * (minorRadius * std::sin(t));
            case Kind::Parabola:
                return frame.origin + frame.x * (t * t / (4.0 * radius)) + frame.y * t;
            case Kind::Hyperbola:
                return frame.origin + frame.x * (radius * std::cosh(t)) + frame.y * (minorRadius * std::sinh(t));
            case Kind::BSpline:
                return spline.At(t);
            default:
                throw std::invalid_argument("a " + name + " is not read yet");
        }
    }

    // a line of degree 1; a circle's or an ellipse's quarter arcs moved into its frame; a parabola's and a hyperbola's one piece, its middle
    // pole where the ends' tangents meet
    ReadCurve ReadCurve::AsBSpline() const {
        if (kind == Kind::BSpline)
            return *this;
        ReadCurve out;
        out.kind = Kind::BSpline;
        Curve<double, Vector3> &s = out.spline;
        if (kind == Kind::Circle || kind == Kind::Ellipse) {
            const Vertex from{std::cos(first), std::sin(first)}, to{std::cos(last), std::sin(last)};
            // a full turn as the file's digits give it
            const bool isWhole = last - first > 2.0 * std::numbers::pi - 1e-9;
            const Curve<double, Vertex> flat = RationalArc(from, isWhole ? from : to, {0.0, 0.0}, 1.0, true, last - first);
            s.degree = flat.degree;
            s.knots = flat.knots;
            s.weights = flat.weights;
            for (const Vertex &p : flat.poles)
                s.poles.push_back(frame.origin + frame.x * (radius * p.x) + frame.y * ((kind == Kind::Circle ? radius : minorRadius) * p.y));
        } else if (kind == Kind::Line) {
            s.degree = 1;
            s.knots = {first, first, last, last};
            s.poles = {At(first), At(last)};
        } else {
            const double middle = 0.5 * (first + last), half = 0.5 * (last - first), weight = kind == Kind::Hyperbola ? std::cosh(half) : 1.0;
            s.degree = 2;
            s.knots = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
            s.poles = {At(first), kind == Kind::Hyperbola ? frame.origin + (At(middle) - frame.origin) * (1.0 / weight) : frame.origin + frame.x * (first * last / (4.0 * radius)) + frame.y * middle,
                       At(last)};
            if (kind == Kind::Hyperbola)
                s.weights = {1.0, weight, 1.0};
        }
        out.first = s.First();
        out.last = s.Last();
        return out;
    }

    bool ReadFace::HasPictures() const {
        return !loops.empty() && std::ranges::all_of(loops, [](const std::vector<ReadUse> &loop) { return std::ranges::all_of(loop, [](const ReadUse &u) { return u.picture.has_value(); }); });
    }

    bool ReadBody::IsOnePlace(uint32_t a, uint32_t b) const {
        return a == b || Norm(vertices[a].point - vertices[b].point) <= std::max(fileTube, vertices[a].tolerance + vertices[b].tolerance);
    }

    std::vector<std::vector<ReadUse>> ReadBody::Chained(std::vector<ReadUse> uses) const {
        std::vector<std::vector<ReadUse>> out;
        while (!uses.empty()) {
            std::vector<ReadUse> &loop = out.emplace_back();
            loop.push_back(std::move(uses.front()));
            uses.erase(uses.begin());
            for (;;) {
                const ReadUse &last = loop.back();
                const uint32_t corner = last.isReversed ? edges[last.edge].start : edges[last.edge].end;
                size_t best = uses.size();
                double least = std::numeric_limits<double>::infinity();
                for (size_t k = 0; k < uses.size(); ++k) {
                    if (!IsOnePlace(uses[k].corner, corner))
                        continue;
                    const double off = last.picture && uses[k].picture ? Norm(uses[k].picture->at[uses[k].isReversed ? 2 : 0] - last.picture->at[last.isReversed ? 0 : 2])
                                       : uses[k].edge == last.edge     ? 1.0
                                                                       : 0.0;
                    if (off < least) {
                        least = off;
                        best = k;
                    }
                }
                if (best == uses.size())
                    break;
                loop.push_back(std::move(uses[best]));
                uses.erase(uses.begin() + (std::ptrdiff_t)best);
            }
        }
        return out;
    }

    Vector3 ReadBody::PointOn(uint32_t edge, double share) const {
        const ReadEdge &e = edges[edge];
        const Vector3 &from = vertices[e.start].point, &to = vertices[e.end].point;
        if (share == 0.0 || share == 1.0)
            return share == 0.0 ? from : to;
        return e.isPole || e.curve.kind == ReadCurve::Kind::Line ? from + (to - from) * share : e.curve.At(e.curve.first + (e.curve.last - e.curve.first) * share);
    }

    // seventeen points: a copy of each next to the one before is told across a full turn
    std::vector<Vector3> ReadBody::CourseOf(const ReadUse &use) const {
        constexpr int steps = 16;
        std::vector<Vector3> out;
        for (int k = 0; k <= steps; ++k)
            out.push_back(PointOn(use.edge, (double)k / steps));
        if (use.isReversed)
            std::reverse(out.begin(), out.end());
        return out;
    }

    Shape3d Shape3dOf(const ReadBody &body, const std::string &call) {
        static Timer timing("planex brep read body");
        Region timed(timing);
        if (std::ranges::all_of(body.faces, &ReadFace::HasPictures))
            return BodyReader(body, call).Read();
        const ReadBody seamed = WithSeams(body, call);
        return BodyReader(seamed, call).Read();
    }

}
