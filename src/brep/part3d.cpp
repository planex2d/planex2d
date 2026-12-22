// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/part3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_set>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/core/centres.hpp"
#include "planex/core/config.hpp"
#include "planex/core/timer.hpp"

namespace planex2d {

    namespace {

        // px3's bound on OCC (shape3.cpp); the tolerance review decides it
        constexpr double tangentAngle = 1e-4;
        // the points along an edge where its two faces are compared, as px3 on OCC
        constexpr int samples = 21;
        // px3's bound on OCC (shape3.cpp) for curvature continuity
        constexpr double curvatureRelative = 1e-4;

        bool IsSameCurvature(double a, double b) { return std::abs(a - b) <= curvatureRelative * std::max(std::abs(a), std::abs(b)); }

        using Matrix3 = std::array<std::array<double, 3>, 3>;

        void Add(std::vector<uint32_t> &to, uint32_t k) {
            if (std::find(to.begin(), to.end(), k) == to.end())
                to.push_back(k);
        }

        double Coord(const Vector3 &v, size_t i) { return i == 0 ? v.x : i == 1 ? v.y : v.z; }

        // each part's second moments moved to the common center
        Moments3d Joined(const std::vector<Moments3d> &parts) {
            Moments3d out;
            Vector3 first{};
            for (const Moments3d &m : parts) {
                out.mass += m.mass;
                first = first + m.center * m.mass;
            }
            if (out.mass == 0.0)
                return out;
            out.center = first * (1.0 / out.mass);
            for (const Moments3d &m : parts) {
                const Vector3 d = m.center - out.center;
                for (size_t i = 0; i < 3; ++i)
                    for (size_t j = 0; j < 3; ++j)
                        out.second[i][j] += m.second[i][j] + m.mass * Coord(d, i) * Coord(d, j);
            }
            return out;
        }

        // OCC's matrix of inertia from the second moments: trace times identity less the moments
        Matrix3 InertiaOf(const Matrix3 &second) {
            const double trace = second[0][0] + second[1][1] + second[2][2];
            Matrix3 out{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    out[i][j] = (i == j ? trace : 0.0) - second[i][j];
            return out;
        }

        // about the middle of the face's box, then moved to its center: the area, the first and the second moments in one
        // pass
        template <bool isSecond>
        Moments3d FaceMoments(const Face3d &f) {
            constexpr size_t values = isSecond ? 10 : 4;
            const BBox3 &b = f.Box();
            const Vector3 c = (b.lo + b.hi) * 0.5;
            const double reach = f.Largest([&](const Vector3 &p, const Vector3 &) { return Norm(p - c); });
            std::array<double, values> size{1.0, reach, reach, reach};
            for (size_t k = 4; k < values; ++k)
                size[k] = reach * reach;
            const std::array<double, values> s = f.Integrate([&](const Vector3 &p, const Vector3 &) {
                std::array<double, values> v{1.0, Coord(p - c, 0), Coord(p - c, 1), Coord(p - c, 2)};
                if constexpr (isSecond)
                    for (size_t i = 0, k = 4; i < 3; ++i)
                        for (size_t j = 0; j <= i; ++j)
                            v[k++] = Coord(p - c, i) * Coord(p - c, j);
                return v;
            }, size);
            Moments3d m;
            m.mass = f.IsDeveloped() ? f.Area() : s[0];
            const Vector3 first{s[1], s[2], s[3]};
            if constexpr (isSecond)
                for (size_t i = 0, k = 4; i < 3; ++i)
                    for (size_t j = 0; j <= i; ++j)
                        m.second[i][j] = m.second[j][i] = s[k++];
            const Vector3 g = first * (1.0 / m.mass);
            m.center = c + g;
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    m.second[i][j] -= m.mass * Coord(g, i) * Coord(g, j);
            return m;
        }

    }

    Part3d::Part3d(Shape3d shape, std::string scope) : shape(std::move(shape)), scope(std::move(scope)) {
        if (!this->scope.empty())
            Number(this->scope);
    }

    uint32_t Part3d::Count(Kind3d kind) const {
        switch (kind) {
            case Kind3d::Solid:
                return (uint32_t)shape.Solids().size();
            case Kind3d::Face:
                return (uint32_t)shape.Faces().size();
            case Kind3d::Edge:
                return (uint32_t)shape.Edges().size();
            default:
                return (uint32_t)shape.Vertices().size();
        }
    }

    // a face's are its domain's
    const Properties &Part3d::Props(Kind3d kind, uint32_t i) const {
        switch (kind) {
            case Kind3d::Solid:
                return shape.Solids()[i].props;
            case Kind3d::Face:
                return shape.Faces()[i].Domain().Props();
            case Kind3d::Edge:
                return shape.Edges()[i].props;
            default:
                return shape.Vertices()[i].props;
        }
    }

    void Part3d::SetProps(Kind3d kind, uint32_t i, Properties p) {
        exported.reset();
        switch (kind) {
            case Kind3d::Solid:
                shape.SetSolidProps(i, std::move(p));
                break;
            case Kind3d::Face:
                shape.SetFaceProps(i, std::move(p));
                break;
            case Kind3d::Edge:
                shape.SetEdgeProps(i, std::move(p));
                break;
            default:
                shape.SetVertexProps(i, std::move(p));
        }
    }

    // without an id the place in the part's list, counted from 1
    std::string Part3d::IdAt(Kind3d kind, uint32_t i) const {
        const Properties &p = Props(kind, i);
        if (p && p->id)
            return *p->id;
        constexpr const char *titles[] = {"Solid", "Face", "Edge", "Vertex"};
        return std::string(titles[(int)kind]) + "." + std::to_string(i + 1);
    }

    // no other element's id may be it or lie under it: a selection by an id takes what lies under it too
    void Part3d::SetIdAt(Kind3d kind, uint32_t i, const std::string &given) {
        CheckUserId(given);
        const std::string head = given + ".";
        for (Kind3d k : {Kind3d::Solid, Kind3d::Face, Kind3d::Edge, Kind3d::Vertex})
            for (uint32_t j = 0; j < Count(k); ++j)
                if (const std::string other = IdAt(k, j); (k != kind || j != i) && (other == given || other.starts_with(head)))
                    throw std::invalid_argument("id '" + given + "' is taken in this shape: " + other);
        SetProps(kind, i, ChangedProperties(Props(kind, i), [&](ShapeProperties &q) { q.id = given; }));
    }

    // what has no id yet is numbered in the order of the part's lists, after the numbers its scope already gave that kind
    void Part3d::Number(const std::string &by) {
        constexpr const char *words[] = {"Solid", "Face", "Edge", "Vertex"};
        for (Kind3d k : {Kind3d::Solid, Kind3d::Face, Kind3d::Edge, Kind3d::Vertex}) {
            const std::string head = by + "." + words[(int)k] + ".";
            int n = 0;
            for (uint32_t i = 0; i < Count(k); ++i)
                if (const Properties &p = Props(k, i); p && p->id && p->id->starts_with(head))
                    n = std::max(n, std::atoi(p->id->c_str() + head.size()));
            for (uint32_t i = 0; i < Count(k); ++i)
                if (const Properties &p = Props(k, i); !p || !p->id)
                    SetProps(k, i, ChangedProperties(p, [&](ShapeProperties &q) { q.id = head + std::to_string(++n); }));
        }
    }

    Part3d Part3d::Rounded(Shape3d result, const std::vector<uint32_t> &edges, const std::string &scope) const {
        Part3d out(std::move(result), "");
        out.scope = this->scope;
        out.NumberPieces();
        const uint32_t faces = out.Count(Kind3d::Face);
        std::vector<bool> isPlaced(faces);
        for (uint32_t f = 0; f < faces; ++f)
            isPlaced[f] = out.Props(Kind3d::Face, f) && out.Props(Kind3d::Face, f)->id;
        const auto touches = [&](uint32_t f, const std::string &held) {
            for (uint32_t x : out.Within(Kind3d::Edge, Kind3d::Face, f))
                for (uint32_t g : out.Around(Kind3d::Edge, x))
                    if (const Properties &p = out.Props(Kind3d::Face, g); g != f && p && p->id && (*p->id == held || p->id->starts_with(held + ".")))
                        return true;
            return false;
        };
        std::vector<uint32_t> order, every(Count(Kind3d::Edge));
        for (uint32_t e = 0; e < (uint32_t)every.size(); ++e)
            every[e] = e;
        std::vector<bool> isDone(every.size(), false);
        for (uint32_t given : edges) {
            if (isDone[given])
                continue;
            for (uint32_t e : Propagated(Kind3d::Edge, {given}, Continuity::Tangent, every)) {
                isDone[e] = true;
                const std::vector<uint32_t> sides = Around(Kind3d::Edge, e);
                if (sides.size() != 2)
                    continue;
                const std::string a = IdAt(Kind3d::Face, sides[0]), b = IdAt(Kind3d::Face, sides[1]);
                for (uint32_t f = 0; f < faces; ++f)
                    if (!isPlaced[f] && touches(f, a) && touches(f, b)) {
                        isPlaced[f] = true;
                        order.push_back(f);
                    }
            }
        }
        for (uint32_t f = 0; f < faces; ++f)
            if (!isPlaced[f])
                order.push_back(f);
        int n = 0;
        for (uint32_t f : order)
            if (const Properties &p = out.Props(Kind3d::Face, f); !p || !p->id)
                out.SetProps(Kind3d::Face, f, ChangedProperties(p, [&](ShapeProperties &q) { q.id = scope + ".Face." + std::to_string(++n); }));
        out.Number(scope);
        return out;
    }

    Part3d Part3d::Featured(Shape3d result, const std::vector<uint32_t> &first, const std::string &scope, bool isNew) const {
        Part3d out(std::move(result), "");
        out.scope = isNew ? scope : this->scope;
        out.NumberPieces();
        int n = 0;
        for (uint32_t f : first)
            if (const Properties &p = out.Props(Kind3d::Face, f); !p || !p->id)
                out.SetProps(Kind3d::Face, f, ChangedProperties(p, [&](ShapeProperties &q) { q.id = scope + ".Face." + std::to_string(++n); }));
        out.Number(scope);
        return out;
    }

    // Glue by the pair rule: a - b and b; as px3's, an empty part takes nothing away, adds nothing and has
    // nothing in common with another
    Part3d Part3d::Combined(Combination how, std::vector<Part3d> parts, const std::string &scope) {
        std::unordered_set<std::string> taken;
        for (size_t k = 0; k < parts.size(); ++k) {
            const std::string head = scope + "." + std::to_string(k + 1) + ".";
            std::vector<std::string> given;
            for (Kind3d kind : {Kind3d::Solid, Kind3d::Face, Kind3d::Edge, Kind3d::Vertex})
                for (uint32_t i = 0; i < parts[k].Count(kind); ++i)
                    if (const Properties &p = parts[k].Props(kind, i); p && p->id) {
                        std::string id = taken.contains(*p->id) ? head + *p->id : *p->id;
                        if (id != *p->id)
                            parts[k].SetProps(kind, i, ChangedProperties(p, [&](ShapeProperties &q) { q.id = id; }));
                        given.push_back(std::move(id));
                    }
            taken.insert(given.begin(), given.end());
        }
        Shape3d shape = parts.empty() ? Shape3d() : std::move(parts[0].shape);
        for (size_t k = 1; k < parts.size(); ++k) {
            if (how != Combination::Compound && (shape.Faces().empty() || parts[k].shape.Faces().empty())) {
                if (how == Combination::Intersect)
                    shape = Shape3d();
                else if (how != Combination::Subtract && shape.Faces().empty())
                    shape = std::move(parts[k].shape);
                continue;
            }
            switch (how) {
                case Combination::Unify:
                    shape = shape.Solids().empty() && parts[k].shape.Solids().empty() ? Sewn(shape, parts[k].shape) : Unite(shape, parts[k].shape);
                    break;
                case Combination::Subtract:
                    shape = Subtract(shape, parts[k].shape);
                    break;
                case Combination::Intersect:
                    shape = Intersect(shape, parts[k].shape);
                    break;
                case Combination::Glue:
                    shape = Glue(shape, parts[k].shape);
                    break;
                default:
                    shape.Add(parts[k].shape);
            }
        }
        Part3d out(std::move(shape), "");
        out.scope = scope;
        out.NumberPieces();
        out.Number(scope);
        return out;
    }

    // the pieces of a split element hold its id: numbered under it in the order of their boxes' centres (`OrderBoxAt`), x,
    // then y, then z, centres within the tolerance of each other in a coordinate tying there; a lone piece keeps the id
    void Part3d::NumberPieces() { NumberPieces({this}, nullptr); }

    void Part3d::NumberPieces(const std::vector<Part3d *> &parts, const std::set<std::string> *only, const std::vector<std::vector<BBox3>> *faceBoxes) {
        static const std::array<std::pair<Kind3d, Timer>, 4> kinds{{{Kind3d::Solid, Timer("planex part number solids")},
                                                                    {Kind3d::Face, Timer("planex part number faces")},
                                                                    {Kind3d::Edge, Timer("planex part number edges")},
                                                                    {Kind3d::Vertex, Timer("planex part number vertices")}}};
        for (const auto &[k, timer] : kinds) {
            Region timed(timer);
            std::map<std::string, std::vector<std::pair<size_t, uint32_t>>> held;
            for (size_t n = 0; n < parts.size(); ++n)
                for (uint32_t i = 0; i < parts[n]->Count(k); ++i)
                    if (const Properties &p = parts[n]->Props(k, i); p && p->id && (!only || only->contains(*p->id)))
                        held[*p->id].emplace_back(n, i);
            for (const auto &[id, pieces] : held) {
                if (pieces.size() < 2)
                    continue;
                std::vector<std::pair<Vector3, size_t>> ordered;
                double size = 0.0;
                for (size_t n = 0; n < pieces.size(); ++n) {
                    const auto &[of, i] = pieces[n];
                    const BBox3 box = parts[of]->OrderBoxAt(k, i, faceBoxes ? &(*faceBoxes)[of] : nullptr);
                    const Vector3 c = (box.lo + box.hi) * 0.5;
                    size = std::max({size, std::abs(c.x), std::abs(c.y), std::abs(c.z)});
                    ordered.emplace_back(c, n);
                }
                SortByCentres<size_t>(ordered, 0, Tol(size));
                for (size_t n = 0; n < ordered.size(); ++n) {
                    const auto &[of, i] = pieces[ordered[n].second];
                    Part3d *part = parts[of];
                    part->SetProps(k, i, ChangedProperties(part->Props(k, i), [&](ShapeProperties &q) { q.id = id + "." + std::to_string(n + 1); }));
                }
            }
        }
    }

    // the mesh sizes of its solids, faces, edges and vertices scaled on request, as px3's on OCC
    Part3d &Part3d::Scale(const Vector3 &p, double s, bool scaleMaxh, bool scaleMinh) {
        shape.Scale(p, s);
        exported.reset();
        if (scaleMaxh || scaleMinh)
            for (Kind3d k : {Kind3d::Solid, Kind3d::Face, Kind3d::Edge, Kind3d::Vertex})
                for (uint32_t i = 0; i < Count(k); ++i)
                    if (const Properties &q = Props(k, i))
                        SetProps(k, i, ScaledSizes(q, s, scaleMaxh, scaleMinh));
        return *this;
    }

    // a pattern's or an assembly's instance: its place in front of every id, also of one that starts with the place by
    // chance
    Part3d Part3d::Prefixed(const std::string &place) const {
        Part3d out(*this);
        const std::string head = place + ".";
        for (Kind3d k : {Kind3d::Solid, Kind3d::Face, Kind3d::Edge, Kind3d::Vertex})
            for (uint32_t i = 0; i < Count(k); ++i)
                if (const Properties &p = Props(k, i); p && p->id)
                    out.SetProps(k, i, ChangedProperties(p, [&](ShapeProperties &q) { q.id = head + *q.id; }));
        return out;
    }

    // the scope of the call that made the part replaced in front of the ids under it, for an id= given after the part was
    // numbered
    void Part3d::Rename(const std::string &to) {
        if (!scope.empty())
            RenameScope(scope, to);
        scope = to;
    }

    void Part3d::RenameScope(const std::string &from, const std::string &to) {
        const std::string head = from + ".";
        for (Kind3d k : {Kind3d::Solid, Kind3d::Face, Kind3d::Edge, Kind3d::Vertex})
            for (uint32_t i = 0; i < Count(k); ++i)
                if (const Properties &p = Props(k, i); p && p->id && p->id->starts_with(head))
                    SetProps(k, i, ChangedProperties(p, [&](ShapeProperties &q) { q.id = to + "." + q.id->substr(head.size()); }));
    }

    // a face's inner edges and vertices after its border's, as OCC's explorer meets the internal ones the export writes
    std::vector<uint32_t> Part3d::Within(Kind3d kind, Kind3d of, uint32_t i) const {
        std::vector<uint32_t> faces, edges, vertices;
        if (of == Kind3d::Solid) {
            for (const OrientedShell &l : shape.Solids()[i].shells)
                for (const OrientedFace &o : shape.Shells()[l.shell].faces)
                    Add(faces, o.face);
        } else if (of == Kind3d::Face)
            faces.push_back(i);
        if (of == Kind3d::Edge)
            edges.push_back(i);
        for (uint32_t f : faces) {
            for (uint32_t e : shape.Faces()[f].Edges3d())
                Add(edges, e);
            for (uint32_t e : shape.Faces()[f].InnerEdges3d())
                Add(edges, e);
        }
        for (uint32_t e : edges) {
            Add(vertices, shape.Edges()[e].start);
            Add(vertices, shape.Edges()[e].end);
        }
        for (uint32_t f : faces)
            for (uint32_t v : shape.Faces()[f].InnerVertices())
                Add(vertices, v);
        return kind == Kind3d::Face ? faces : kind == Kind3d::Edge ? edges : vertices;
    }

    std::vector<uint32_t> Part3d::Around(Kind3d of, uint32_t i) const {
        std::vector<uint32_t> out;
        if (of == Kind3d::Edge) {
            for (uint32_t f : shape.Edges()[i].faces)
                Add(out, f);
            return out;
        }
        for (uint32_t e = 0; e < (uint32_t)shape.Edges().size(); ++e)
            if (shape.Edges()[e].start == i || shape.Edges()[e].end == i)
                out.push_back(e);
        return out;
    }

    std::vector<uint32_t> Part3d::OuterEdges(uint32_t face) const {
        std::vector<uint32_t> out;
        const Wire outer = shape.Faces()[face].Domain().Outer();
        for (const Edge &e : outer.Edges())
            if (const Properties &p = PropsOf(e); p && p->edge3d)
                Add(out, *p->edge3d);
        return out;
    }

    // by the face's first use in a shell, and that shell's in a solid
    bool Part3d::IsTurned(uint32_t face) const {
        for (uint32_t h = 0; h < (uint32_t)shape.Shells().size(); ++h)
            for (const OrientedFace &o : shape.Shells()[h].faces)
                if (o.face == face) {
                    bool turned = o.isReversed;
                    for (const Solid3d &s : shape.Solids())
                        for (const OrientedShell &l : s.shells)
                            if (l.shell == h)
                                return turned != l.isReversed;
                    return turned;
                }
        return false;
    }

    // a planar face's plane through its map's origin along the outward normal
    std::optional<Axis> Part3d::PlaneAt(uint32_t face) const {
        const PlaneMap *plane = std::get_if<PlaneMap>(&shape.Faces()[face].Map());
        if (!plane)
            return std::nullopt;
        return Axis{plane->frame.Origin(), IsTurned(face) ? plane->frame.Normal() * -1.0 : plane->frame.Normal()};
    }

    Vector3 Part3d::OutwardNormal(uint32_t face, const Vector3 &p) const {
        const Face3d &f = shape.Faces()[face];
        const Vector3 n = f.NormalAt(f.UVOf(p));
        return IsTurned(face) ? n * -1.0 : n;
    }

    std::optional<double> Part3d::FirstHit(const Vector3 &origin, const Vector3 &direction, const std::vector<uint32_t> &faces) const {
        std::optional<double> first;
        for (uint32_t f : faces) {
            const BBox3 &box = shape.Faces()[f].Box();
            const double far = Norm(origin - (box.lo + box.hi) * 0.5) + Norm(box.hi - box.lo);
            for (const RayHit &h : shape.Faces()[f].Hits(origin, direction, far))
                if (h.where != Where::Outside && h.t > curveConfusion && (!first || h.t < *first))
                    first = h.t;
        }
        return first;
    }

    // faces across an edge: their outward normals at samples along it within tangentAngle; edges at a vertex: one leaves
    // where the other arrives
    bool Part3d::Continues(Kind3d kind, uint32_t across, uint32_t from, uint32_t to, Continuity c) const {
        if (c == Continuity::Point)
            return true;
        if (kind == Kind3d::Face) {
            const Edge3d &e = shape.Edges()[across];
            for (int k = 0; k < samples; ++k) {
                const double t = (double)k / (samples - 1);
                const Vector3 p = e.PointAtFraction(t);
                if (AngleBetween(OutwardNormal(from, p), OutwardNormal(to, p)) > tangentAngle)
                    return false;
                if (c == Continuity::Curvature) {
                    const Vector3 tangent = e.TangentAtFraction(t);
                    if (!IsSameCurvature(AcrossCurvature(from, p, tangent), AcrossCurvature(to, p, tangent)))
                        return false;
                }
            }
            return true;
        }
        const auto away = [&](uint32_t edge) {
            const Edge3d &e = shape.Edges()[edge];
            return e.start == across ? e.TangentAtFraction(0.0) : e.TangentAtFraction(1.0) * -1.0;
        };
        if (AngleBetween(away(from), away(to) * -1.0) > tangentAngle)
            return false;
        if (c == Continuity::Tangent)
            return true;
        const auto bend = [&](uint32_t edge) {
            const Edge3d &e = shape.Edges()[edge];
            if (std::holds_alternative<Spline3d>(e.curve))
                throw std::invalid_argument("propagate=px.Curvature: the curvature of a body edge that is a spline is not on px3's own kernel yet");
            return e.CurvatureAlong(e.start == across ? 0.0 : 1.0);
        };
        const Vector3 ka = bend(from), kb = bend(to);
        return Norm(ka - kb) <= curvatureRelative * std::max(Norm(ka), Norm(kb));
    }

    // the face's normal curvature at p across an edge running along tangent there, about its outward normal (px3 on OCC's
    // SideAt)
    double Part3d::AcrossCurvature(uint32_t face, const Vector3 &p, const Vector3 &tangent) const {
        const Face3d &f = shape.Faces()[face];
        const SurfacePartials s = Partials(f.Map(), f.UVOf(p));
        const Vector3 n = OutwardNormal(face, p), d = Normalized(Cross(n, tangent));
        const double e = Dot(s.u, s.u), g = Dot(s.v, s.v), m = Dot(s.u, s.v), det = e * g - m * m;
        const double a = (Dot(d, s.u) * g - Dot(d, s.v) * m) / det, b = (Dot(d, s.v) * e - Dot(d, s.u) * m) / det;
        return a * a * Dot(s.uu, n) + 2.0 * a * b * Dot(s.uv, n) + b * b * Dot(s.vv, n);
    }

    // a branch counts among the elements chosen from (a face's edges), as in 2D: a box's top edges chain round the top
    // though a side edge meets each corner
    std::vector<uint32_t> Part3d::Propagated(Kind3d kind, const std::vector<uint32_t> &seeds, Continuity c, const std::vector<uint32_t> &among) const {
        std::vector<bool> allowed(Count(kind), false), taken(Count(kind), false);
        for (uint32_t k : among)
            allowed[k] = true;
        for (uint32_t s : seeds)
            taken[s] = true;
        std::vector<uint32_t> out = seeds;
        for (size_t n = 0; n < out.size(); ++n) {
            const uint32_t from = out[n];
            const std::vector<uint32_t> acrossAll =
                kind == Kind3d::Face ? Within(Kind3d::Edge, Kind3d::Face, from) : Within(Kind3d::Vertex, Kind3d::Edge, from);
            for (uint32_t across : acrossAll) {
                std::optional<uint32_t> next;
                int continuing = 0;
                for (uint32_t o : Around(kind == Kind3d::Face ? Kind3d::Edge : Kind3d::Vertex, across))
                    if (o != from && allowed[o] && Continues(kind, across, from, o, c)) {
                        ++continuing;
                        next = o;
                    }
                if (continuing == 1 && !taken[*next]) {
                    taken[*next] = true;
                    out.push_back(*next);
                }
            }
        }
        return out;
    }

    std::string Part3d::Kind() const {
        if (shape.Solids().size() == 1)
            return "solid";
        if (shape.Solids().empty() && shape.Shells().size() == 1)
            return "shell";
        if (shape.Shells().empty() && shape.Faces().size() == 1)
            return "face";
        return "compound";
    }

    // a face's map's word: 'fillet' for the rolling-ball face
    std::string Part3d::KindAt(Kind3d kind, uint32_t i) const {
        constexpr const char *surfaces[] = {"plane", "cylinder", "cone", "sphere", "torus", "fillet", "bspline", "offset", "swept"};
        switch (kind) {
            case Kind3d::Solid:
                return "solid";
            case Kind3d::Face:
                return surfaces[shape.Faces()[i].Map().index()];
            case Kind3d::Edge:
                return shape.Edges()[i].Kind();
            default:
                return "vertex";
        }
    }

    Moments3d Part3d::MomentsAt(Kind3d kind, uint32_t i, bool isSecond) const {
        if (kind == Kind3d::Vertex)
            return {0.0, shape.Vertices()[i].point, {}};
        if (kind == Kind3d::Edge)
            return shape.Edges()[i].Moments();
        if (kind == Kind3d::Face)
            return isSecond ? FaceMoments<true>(shape.Faces()[i]) : FaceMoments<false>(shape.Faces()[i]);
        return isSecond ? SolidMoments<true>(i) : SolidMoments<false>(i);
    }

    // by the divergence theorem over its faces about the middle of their boxes, then moved to its center: the volume of
    // (r . n) / 3, the first moments of r_i^2 n_i / 2, the second of r_i^3 n_i / 3 and r_i r_j r_k n_k, in one pass over
    // each face
    template <bool isSecond>
    Moments3d Part3d::SolidMoments(uint32_t i) const {
        constexpr size_t values = isSecond ? 10 : 4;
        BBox3 box;
        for (uint32_t f : Within(Kind3d::Face, Kind3d::Solid, i))
            box.Grow(shape.Faces()[f].Box());
        const Vector3 c = (box.lo + box.hi) * 0.5;
        Moments3d m;
        Vector3 first{};
        for (const Shell3d &shell : shape.Solids()[i].Boundary(shape))
            for (const OrientedFace &o : shell.faces) {
                const Face3d &f = shape.Faces()[o.face];
                const double sign = o.isReversed ? -1.0 : 1.0;
                const double reach = f.Largest([&](const Vector3 &p, const Vector3 &) { return Norm(p - c); });
                std::array<double, values> size{reach, reach * reach, reach * reach, reach * reach};
                for (size_t k = 4; k < values; ++k)
                    size[k] = reach * reach * reach;
                const std::array<double, values> s = f.Integrate([&](const Vector3 &p, const Vector3 &n) {
                    const Vector3 r = p - c;
                    std::array<double, values> v{Dot(r, n) / 3.0};
                    for (size_t a = 0; a < 3; ++a)
                        v[1 + a] = 0.5 * Coord(r, a) * Coord(r, a) * Coord(n, a);
                    if constexpr (isSecond) {
                        for (size_t a = 0; a < 3; ++a)
                            v[4 + a] = Coord(r, a) * Coord(r, a) * Coord(r, a) * Coord(n, a) / 3.0;
                        for (size_t a = 0, k = 7; a < 3; ++a)
                            for (size_t b = a + 1; b < 3; ++b)
                                v[k++] = Coord(r, a) * Coord(r, b) * Coord(r, 3 - a - b) * Coord(n, 3 - a - b);
                    }
                    return v;
                }, size);
                m.mass += sign * s[0];
                first = first + Vector3{sign * s[1], sign * s[2], sign * s[3]};
                if constexpr (isSecond) {
                    for (size_t a = 0; a < 3; ++a)
                        m.second[a][a] += sign * s[4 + a];
                    for (size_t a = 0, k = 7; a < 3; ++a)
                        for (size_t b = a + 1; b < 3; ++b) {
                            m.second[a][b] += sign * s[k];
                            m.second[b][a] += sign * s[k++];
                        }
                }
            }
        const Vector3 g = first * (1.0 / m.mass);
        m.center = c + g;
        for (size_t a = 0; a < 3; ++a)
            for (size_t b = 0; b < 3; ++b)
                m.second[a][b] -= m.mass * Coord(g, a) * Coord(g, b);
        return m;
    }

    // the least box; a fillet's or B-spline face's the box of its whole surface (Face3d::TightBox)
    BBox3 Part3d::BoxAt(Kind3d kind, uint32_t i) const {
        BBox3 box;
        if (kind == Kind3d::Vertex)
            box.Grow(shape.Vertices()[i].point);
        else if (kind == Kind3d::Edge)
            box = shape.Edges()[i].TightBox();
        else if (kind == Kind3d::Face)
            box = shape.Faces()[i].TightBox();
        else
            for (uint32_t f : Within(Kind3d::Face, Kind3d::Solid, i))
                box.Grow(shape.Faces()[f].TightBox());
        return box;
    }

    std::vector<BBox3> Part3d::FaceOrderBoxes() const {
        std::vector<BBox3> out;
        for (const Face3d &f : shape.Faces())
            out.push_back(f.OrderBox());
        return out;
    }

    BBox3 Part3d::OrderBoxAt(Kind3d kind, uint32_t i, const std::vector<BBox3> *faceBoxes) const {
        const auto faceBox = [&](uint32_t f) { return faceBoxes ? (*faceBoxes)[f] : shape.Faces()[f].OrderBox(); };
        if (kind == Kind3d::Face)
            return faceBox(i);
        if (kind != Kind3d::Solid)
            return BoxAt(kind, i);
        BBox3 box;
        for (uint32_t f : Within(Kind3d::Face, Kind3d::Solid, i))
            box.Grow(faceBox(f));
        return box;
    }

    BBox3 Part3d::OrderBox(const std::vector<BBox3> *faceBoxes) const {
        static const Timer timer("planex part order box");
        Region timed(timer);
        const Kind3d main = Count(Kind3d::Face) ? Kind3d::Face : Count(Kind3d::Edge) ? Kind3d::Edge : Kind3d::Vertex;
        BBox3 box;
        for (uint32_t k = 0; k < Count(main); ++k)
            box.Grow(OrderBoxAt(main, k, faceBoxes));
        return box;
    }

    TrimPiece Part3d::TrimPieceOf(const TrimRule3d &rule, int side, const std::vector<BBox3> *faceBoxes) const {
        TrimPiece out{0.0, {}, side};
        if (rule.kind == TrimRule::KeepLargest || rule.kind == TrimRule::KeepSmallest) {
            if (Count(Kind3d::Solid))
                out.size = Moments(false).mass;
            else
                for (uint32_t f = 0; f < Count(Kind3d::Face); ++f)
                    out.size += shape.Faces()[f].Area();
        } else if (rule.kind == TrimRule::KeepClosest || rule.kind == TrimRule::RemoveClosest) {
            const BBox3 box = OrderBox(faceBoxes);
            out.center = (box.lo + box.hi) * 0.5;
        }
        return out;
    }

    // a line's direction from its start to its end; a circle's or arc's center is the circle's; a plane's normal points
    // out of the material. For now a cone face's radius and axis point are at its first circle in the part's order, as
    // px3's at the base; without one at its border point farthest from the tip
    Measured3d Part3d::MeasureAt(Kind3d kind, uint32_t i) const {
        Measured3d m;
        m.type = kind == Kind3d::Vertex ? "point" : KindAt(kind, i);
        m.box = BoxAt(kind, i);
        const Moments3d moments = MomentsAt(kind, i);
        m.center = moments.center;
        m.inertia = InertiaOf(moments.second);
        if (kind == Kind3d::Vertex)
            return m;
        m.solids = kind == Kind3d::Solid ? 1 : 0;
        const std::vector<uint32_t> faces = kind == Kind3d::Edge ? std::vector<uint32_t>{} : Within(Kind3d::Face, kind, i);
        const std::vector<uint32_t> edges = Within(Kind3d::Edge, kind, i);
        m.faces = (uint32_t)faces.size();
        m.edges = (uint32_t)edges.size();
        for (uint32_t f : faces)
            m.area += shape.Faces()[f].Area();
        for (uint32_t e : edges)
            m.length += shape.Edges()[e].Length();
        if (kind == Kind3d::Solid)
            m.volume = moments.mass;
        if (kind == Kind3d::Edge) {
            const Edge3d &e = shape.Edges()[i];
            if (e.IsLine())
                m.direction = Normalized(e.PointAtFraction(1.0) - e.PointAtFraction(0.0));
            else if (const std::optional<Round3d> r = e.Round()) {
                m.center = r->center;
                m.radius = r->radius;
                m.angle = r->sweep * 180.0 / std::numbers::pi;
                m.axis = std::array<Vector3, 2>{r->center, r->axis};
            }
        }
        if (kind == Kind3d::Face)
            std::visit([&](const auto &map) {
                using M = std::decay_t<decltype(map)>;
                if constexpr (std::is_same_v<M, PlaneMap>)
                    m.normal = IsTurned(i) ? map.frame.Normal() * -1.0 : map.frame.Normal();
                else if constexpr (std::is_same_v<M, CylinderMap> || std::is_same_v<M, SphereMap>) {
                    m.axis = std::array<Vector3, 2>{map.frame.Origin(), map.frame.Normal()};
                    m.radius = map.radius;
                } else if constexpr (std::is_same_v<M, ConeMap>) {
                    m.halfAngle = map.halfAngle * 180.0 / std::numbers::pi;
                    std::vector<uint32_t> border = edges;
                    std::sort(border.begin(), border.end());
                    for (uint32_t e : border)
                        if (const std::optional<Round3d> r = shape.Edges()[e].Round()) {
                            m.radius = r->radius;
                            m.axis = std::array<Vector3, 2>{r->center, map.frame.Normal()};
                            return;
                        }
                    const Vector3 &apex = map.frame.Origin(), &along = map.frame.Normal();
                    std::optional<Vector3> foot;
                    for (uint32_t v : Within(Kind3d::Vertex, Kind3d::Face, i)) {
                        const Vector3 &p = shape.Vertices()[v].point, at = apex + along * Dot(p - apex, along);
                        if (!foot || Dot(at - *foot, along) > 0.0) {
                            foot = at;
                            m.radius = Norm(p - at);
                        }
                    }
                    m.axis = std::array<Vector3, 2>{foot ? *foot : apex, along};
                } else if constexpr (std::is_same_v<M, TorusMap>) {
                    m.axis = std::array<Vector3, 2>{map.frame.Origin(), map.frame.Normal()};
                    m.radius = std::abs(map.majorRadius);
                    m.radius2 = map.minorRadius;
                }
            }, shape.Faces()[i].Map());
        return m;
    }

    Moments3d Part3d::Moments(bool isSecond) const {
        const Kind3d main = Count(Kind3d::Solid) ? Kind3d::Solid : Count(Kind3d::Face) ? Kind3d::Face : Kind3d::Edge;
        std::vector<Moments3d> parts;
        for (uint32_t k = 0; k < Count(main); ++k)
            parts.push_back(MomentsAt(main, k, isSecond));
        return Joined(parts);
    }

    // the center and inertia of the volume, without solids of the area, without faces of the length; an empty part's at
    // the origin. The box holds its faces, the edges no face holds and the points no edge holds
    Measured3d Part3d::Measure() const {
        Measured3d m;
        m.type = Kind();
        m.solids = Count(Kind3d::Solid);
        m.faces = Count(Kind3d::Face);
        m.edges = Count(Kind3d::Edge);
        for (uint32_t f = 0; f < m.faces; ++f) {
            m.area += shape.Faces()[f].Area();
            m.box.Grow(shape.Faces()[f].TightBox());
        }
        std::vector<bool> isOnEdge(shape.Vertices().size(), false);
        for (uint32_t e = 0; e < m.edges; ++e) {
            const Edge3d &edge = shape.Edges()[e];
            m.length += edge.Length();
            if (!m.faces || edge.faces.empty())
                m.box.Grow(edge.TightBox());
            isOnEdge[edge.start] = isOnEdge[edge.end] = true;
        }
        for (uint32_t v = 0; v < (uint32_t)shape.Vertices().size(); ++v)
            if (!isOnEdge[v])
                m.box.Grow(shape.Vertices()[v].point);
        const Moments3d all = Moments(true);
        if (m.solids)
            m.volume = all.mass;
        m.center = all.center;
        m.inertia = InertiaOf(all.second);
        return m;
    }

}
