// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/io/brepread.hpp"

#include <map>
#include <numbers>
#include <utility>

#include "planex/brep/edge3d.hpp"
#include "planex/brep/wrappedknots.hpp"
#include "planex/core/timer.hpp"

namespace planex2d {

    class BrepBody {
        private:
            using Trsf = BrepReader::Trsf;
            using CurveData = BrepReader::CurveData;
            using SurfaceData = BrepReader::SurfaceData;
            using Child = BrepReader::Child;
            using TShape = BrepReader::TShape;
            // a shape at a place: one entity however often it is met
            using Placed = std::pair<size_t, std::array<double, 12>>;

            const BrepReader &file;
            ReadBody body;
            std::map<Placed, uint32_t> vertices, edges, faces, shells;

            [[noreturn]] static void Refuse(const std::string &what) { throw std::invalid_argument("FromBrep: " + what); }
            const TShape &ShapeOf(const Child &c) const { return file.shapes.at(c.shape); }
            static Placed KeyOf(const Child &c) { return {c.shape, c.location.m}; }
            static Child Within(const Child &parent, const Child &c);
            static Vector3 At(const std::vector<double> &n, size_t k) { return {n[k], n[k + 1], n[k + 2]}; }
            static double TurnOf(const Trsf &l);

            ReadCurve CurveOf(const CurveData &c, const Trsf &l) const;
            ReadCurve StretchOf(const CurveData &c, const Trsf &l, double first, double last) const;
            ReadSurface SurfaceOf(const SurfaceData &s, const Trsf &l) const;
            std::optional<ReadPicture> PictureOf(const Child &edge, const Child &face, bool isReversed) const;
            uint32_t VertexAt(const Child &c);
            uint32_t EdgeAt(const Child &c);
            uint32_t FaceAt(const Child &c);
            uint32_t ShellAt(const Child &c);
            void SetRange(ReadFace &face) const;
            void Add(const Child &c);

        public:
            explicit BrepBody(const BrepReader &file) : file(file) {
                Add(*file.root);
                std::vector<bool> isBounding(body.edges.size(), false);
                for (const ReadFace &f : body.faces)
                    for (const std::vector<ReadUse> &loop : f.loops)
                        for (const ReadUse &u : loop)
                            isBounding[u.edge] = true;
                for (size_t e = 0; e < body.edges.size(); ++e)
                    if (ReadCurve &c = body.edges[e].curve; !isBounding[e] && c.kind != ReadCurve::Kind::Line && c.kind != ReadCurve::Kind::Circle)
                        c = c.AsBSpline();
            }
            ReadBody Take() && { return std::move(body); }
    };

    BrepBody::Child BrepBody::Within(const Child &parent, const Child &c) {
        Child out = BrepReader::Located(parent, c);
        if (parent.orientation == '-' && (c.orientation == '+' || c.orientation == '-'))
            out.orientation = c.orientation == '+' ? '-' : '+';
        return out;
    }

    // 1, or -1 for a mirror; a file's fifteen digits of three unit directions give their volume to about 1e-14
    double BrepBody::TurnOf(const Trsf &l) {
        const Vector3 x = l.Direction({1.0, 0.0, 0.0}), y = l.Direction({0.0, 1.0, 0.0}), z = l.Direction({0.0, 0.0, 1.0});
        const double volume = Dot(Cross(x, y), z);
        if (std::abs(std::abs(volume) - 1.0) > 1e-9)
            Refuse("a shape is placed with a scale of " + NumberText(std::cbrt(std::abs(volume))) + ", which is not read yet");
        return volume > 0.0 ? 1.0 : -1.0;
    }

    // a curve's frame stays right-handed under a mirror, so that its parameter runs on as before
    ReadCurve BrepBody::CurveOf(const CurveData &c, const Trsf &l) const {
        ReadCurve out;
        const std::vector<double> &n = c.numbers;
        if (c.type == 8) {
            out = CurveOf(c.basis.front(), l);
            out.first = n[0];
            out.last = n[1];
            return out;
        }
        if (c.type == 1) {
            out.frame.origin = l.Point(At(n, 0));
            out.frame.x = Normalized(l.Direction(At(n, 3)));
            return out;
        }
        if (c.type >= 2 && c.type <= 5) {
            static constexpr ReadCurve::Kind kinds[] = {ReadCurve::Kind::Circle, ReadCurve::Kind::Ellipse, ReadCurve::Kind::Parabola, ReadCurve::Kind::Hyperbola};
            out.kind = kinds[c.type - 2];
            out.name = "conic";
            out.frame.origin = l.Point(At(n, 0));
            out.frame.x = l.Direction(At(n, 6));
            out.frame.y = l.Direction(At(n, 9));
            out.frame.normal = Cross(out.frame.x, out.frame.y);
            out.radius = n[12];
            out.minorRadius = n.size() > 13 ? n[13] : 0.0;
            return out;
        }
        if (c.type != 7)
            Refuse("an offset curve is not read yet");
        out.kind = ReadCurve::Kind::BSpline;
        const WrappedKnots w(c.knots, (size_t)c.degree, c.poles.size(), c.periodic);
        out.spline.degree = (size_t)c.degree;
        out.spline.closed = c.periodic;
        out.spline.knots = w.knots;
        for (const size_t row : w.rows) {
            out.spline.poles.push_back(l.Point(c.poles.at(row)));
            if (!c.weights.empty())
                out.spline.weights.push_back(c.weights.at(row));
        }
        return out;
    }

    // a periodic spline's stretch may run past its period's end: taken from two periods. One that starts at a period's end within
    // the file's digits starts the next
    ReadCurve BrepBody::StretchOf(const CurveData &given, const Trsf &l, double first, double last) const {
        const CurveData *c = &given;
        while (c->type == 8)
            c = &c->basis.front();
        ReadCurve out = CurveOf(*c, l);
        out.first = first;
        out.last = last;
        if (out.kind != ReadCurve::Kind::BSpline)
            return out;
        if (c->periodic) {
            const double period = c->knots.back() - c->knots.front(), turns = std::floor((first - c->knots.front()) / period + 1e-9);
            const WrappedKnots w(c->knots, (size_t)c->degree, c->poles.size(), true, 2);
            Curve<double, Vector3> twice;
            twice.degree = (size_t)c->degree;
            twice.knots = w.knots;
            for (const size_t row : w.rows) {
                twice.poles.push_back(l.Point(c->poles.at(row)));
                if (!c->weights.empty())
                    twice.weights.push_back(c->weights.at(row));
            }
            out.spline = twice.Segment(first - turns * period, last - turns * period);
        } else if (first > out.spline.First() || last < out.spline.Last())
            out.spline = out.spline.Segment(std::max(first, out.spline.First()), std::min(last, out.spline.Last()));
        out.first = out.spline.First();
        out.last = out.spline.Last();
        return out;
    }

    ReadSurface BrepBody::SurfaceOf(const SurfaceData &s, const Trsf &l) const {
        ReadSurface out;
        const std::vector<double> &n = s.numbers;
        const double turn = TurnOf(l);
        const auto frame = [&] { return ReadFrame{l.Point(At(n, 0)), Normalized(l.Direction(At(n, 3))), Normalized(l.Direction(At(n, 6))), Normalized(l.Direction(At(n, 9)))}; };
        switch (s.type) {
            case 1:
                out.frame = frame();
                return out;
            case 2:
            case 4:
                out.kind = s.type == 2 ? ReadSurface::Kind::Cylinder : ReadSurface::Kind::Sphere;
                out.frame = frame();
                out.radius = n[12];
                return out;
            case 3:
                out.kind = ReadSurface::Kind::Cone;
                out.frame = frame();
                out.radius = n[12];
                out.halfAngle = n[13];
                out.frame.origin = out.frame.origin - out.frame.normal * (n[12] / std::tan(n[13]));
                return out;
            case 5:
                out.kind = ReadSurface::Kind::Torus;
                out.frame = frame();
                out.radius = n[12];
                out.minorRadius = n[13];
                return out;
            case 6:
                out.kind = ReadSurface::Kind::Extrusion;
                out.frame.normal = Normalized(l.Direction(At(n, 0)));
                out.curve = CurveOf(s.curve.front(), l);
                return out;
            case 7:
                // a mirror turns the way round the axis
                out.kind = ReadSurface::Kind::Revolution;
                out.frame.origin = l.Point(At(n, 0));
                out.frame.normal = Normalized(l.Direction(At(n, 3))) * turn;
                out.curve = CurveOf(s.curve.front(), l);
                return out;
            case 9: {
                out.kind = ReadSurface::Kind::BSpline;
                const size_t nv = s.count[1];
                const WrappedKnots u(s.knots[0], (size_t)s.degree[0], s.count[0], s.periodic[0]), v(s.knots[1], (size_t)s.degree[1], nv, s.periodic[1]);
                std::vector<Vector3> poles;
                std::vector<double> weights;
                for (const size_t i : u.rows)
                    for (const size_t j : v.rows) {
                        poles.push_back(l.Point(s.poles.at(i * nv + j)));
                        if (!s.weights.empty())
                            weights.push_back(s.weights.at(i * nv + j));
                    }
                const auto isSame = [&](size_t a, size_t b) { return poles[a] == poles[b] && (weights.empty() || weights[a] == weights[b]); };
                const size_t rows = u.rows.size(), columns = v.rows.size();
                std::array<bool, 2> isClosed{true, true};
                for (size_t j = 0; j < columns; ++j)
                    isClosed[0] = isClosed[0] && isSame(j, (rows - 1) * columns + j);
                for (size_t i = 0; i < rows; ++i)
                    isClosed[1] = isClosed[1] && isSame(i * columns, i * columns + columns - 1);
                out.spline = BSplineMap((size_t)s.degree[0], (size_t)s.degree[1], u.knots, v.knots, std::move(poles), std::move(weights), s.periodic[0] || isClosed[0], s.periodic[1] || isClosed[1]);
                return out;
            }
            case 10:
                return SurfaceOf(s.basis.front(), l);
            default:
                out = SurfaceOf(s.basis.front(), l);
                if (out.kind != ReadSurface::Kind::BSpline && out.kind != ReadSurface::Kind::Extrusion && out.kind != ReadSurface::Kind::Revolution)
                    Refuse("the offset of a plane, a cylinder, a cone, a sphere or a torus is not read yet");
                out.offset += n[0] * turn;
                out.isOffset = true;
                return out;
        }
    }

    // the edge's curve on the face's own surface at the face's place
    std::optional<ReadPicture> BrepBody::PictureOf(const Child &edge, const Child &face, bool isReversed) const {
        const TShape &f = ShapeOf(face);
        const Trsf at = face.location * f.surfaceLocation;
        const BrepReader::PictureData *best = nullptr;
        double least = fileTube;
        for (const BrepReader::PictureData &p : ShapeOf(edge).pictures) {
            if (p.surface != f.surface)
                continue;
            const Trsf own = edge.location * p.location;
            double off = 0.0;
            for (size_t k = 0; k < 12; ++k)
                off = std::max(off, std::abs(own.m[k] - at.m[k]));
            if (off <= least) {
                least = off;
                best = &p;
            }
        }
        if (!best)
            return std::nullopt;
        const CurveData *c = &file.flatCurves.at((isReversed && best->second > 0 ? best->second : best->curve) - 1);
        while (c->type == 8)
            c = &c->basis.front();
        if (c->type == 9)
            return std::nullopt;
        const ReadCurve flat = StretchOf(*c, Trsf{}, best->first, best->last);
        const auto pointAt = [&](double t) {
            const Vector3 p = flat.At(t);
            return Vertex{p.x, p.y};
        };
        ReadPicture out{{pointAt(flat.first), pointAt(0.5 * (flat.first + flat.last)), pointAt(flat.last)}, {}, {}};
        if (flat.kind == ReadCurve::Kind::Line) {
            out.direction = Vertex{flat.frame.x.x, flat.frame.x.y};
            return out;
        }
        const Curve<double, Vector3> s = flat.AsBSpline().spline;
        out.curve.emplace();
        out.curve->degree = s.degree;
        out.curve->knots = s.knots;
        out.curve->weights = s.weights;
        for (const Vector3 &p : s.poles)
            out.curve->poles.push_back({p.x, p.y});
        return out;
    }

    uint32_t BrepBody::VertexAt(const Child &c) {
        const auto [it, isNew] = vertices.try_emplace(KeyOf(c), (uint32_t)body.vertices.size());
        if (isNew)
            body.vertices.push_back({c.location.Point(ShapeOf(c).point), ShapeOf(c).tolerance, nullptr});
        return it->second;
    }

    uint32_t BrepBody::EdgeAt(const Child &c) {
        const auto [it, isNew] = edges.try_emplace(KeyOf(c), (uint32_t)body.edges.size());
        if (!isNew)
            return it->second;
        const TShape &t = ShapeOf(c);
        std::optional<uint32_t> start, end;
        for (const Child &v : t.children)
            if (v.orientation == '+' || v.orientation == '-')
                (v.orientation == '+' ? start : end) = VertexAt(BrepReader::Located(c, v));
        const std::string name = "edge " + std::to_string(it->second);
        if (!start || !end)
            Refuse(name + " has no vertex at an end");
        ReadEdge e;
        e.start = *start;
        e.end = *end;
        e.isPole = t.isDegenerated;
        e.tolerance = t.tolerance;
        if (!e.isPole) {
            if (t.curve == 0)
                Refuse(name + " has no curve in space, only pictures on its faces, which is not read yet");
            e.curve = StretchOf(file.curves.at(t.curve - 1), c.location * t.curveLocation, t.first, t.last);
        }
        body.edges.push_back(std::move(e));
        return it->second;
    }

    // the pictures' poles hold them: a swept surface built over that range holds the face
    void BrepBody::SetRange(ReadFace &face) const {
        if (!face.HasPictures())
            return;
        BBox box;
        std::map<uint32_t, Vertex> middles;
        std::array<double, 2> apart{0.0, 0.0};
        for (const std::vector<ReadUse> &loop : face.loops)
            for (const ReadUse &u : loop) {
                for (const Vertex &p : u.picture->at)
                    box.Grow(p);
                if (u.picture->curve)
                    for (const Vertex &p : u.picture->curve->poles)
                        box.Grow(p);
                const auto [it, isNew] = middles.try_emplace(u.edge, u.picture->at[1]);
                if (!isNew)
                    apart = {std::max(apart[0], std::abs(u.picture->at[1].x - it->second.x)), std::max(apart[1], std::abs(u.picture->at[1].y - it->second.y))};
            }
        face.range = {box.x0, box.x1, box.y0, box.y1};
        if (apart[0] > 0.0 || apart[1] > 0.0)
            face.isClosed[apart[0] * (box.y1 - box.y0) >= apart[1] * (box.x1 - box.x0) ? 0 : 1] = true;
    }

    uint32_t BrepBody::FaceAt(const Child &c) {
        const auto [it, isNew] = faces.try_emplace(KeyOf(c), (uint32_t)body.faces.size());
        if (!isNew)
            return it->second;
        const uint32_t index = it->second;
        const TShape &t = ShapeOf(c);
        if (t.surface == 0)
            Refuse("face " + std::to_string(index) + " has no surface, only a mesh");
        ReadFace out;
        out.surface = SurfaceOf(file.surfaces.at(t.surface - 1), c.location * t.surfaceLocation);
        out.tolerance = t.tolerance;
        Child forward = c;
        forward.orientation = '+';
        for (const Child &w : t.children) {
            if (ShapeOf(w).type != "Wi")
                continue;
            const Child wire = Within(forward, w);
            std::vector<ReadUse> uses;
            for (const Child &x : ShapeOf(w).children) {
                const Child e = Within(wire, x);
                if (e.orientation != '+' && e.orientation != '-')
                    continue;
                const bool isReversed = e.orientation == '-';
                const uint32_t k = EdgeAt(e);
                uses.push_back({k, isReversed ? body.edges[k].end : body.edges[k].start, isReversed, PictureOf(e, c, isReversed)});
            }
            for (std::vector<ReadUse> &loop : body.Chained(std::move(uses)))
                out.loops.push_back(std::move(loop));
        }
        SetRange(out);
        body.faces.push_back(std::move(out));
        return index;
    }

    uint32_t BrepBody::ShellAt(const Child &c) {
        const auto [it, isNew] = shells.try_emplace(KeyOf(c), (uint32_t)body.shells.size());
        if (!isNew)
            return it->second;
        const uint32_t index = it->second;
        std::vector<ReadFaceUse> uses;
        for (const Child &x : ShapeOf(c).children)
            if (const Child f = Within(c, x); ShapeOf(f).type == "Fa")
                uses.push_back({FaceAt(f), f.orientation == '-'});
        body.shells.push_back(std::move(uses));
        return index;
    }

    void BrepBody::Add(const Child &c) {
        const TShape &t = ShapeOf(c);
        if (t.type == "So") {
            ReadSolid solid{{}, nullptr, TurnOf(c.location) < 0.0};
            for (const Child &x : t.children)
                if (const Child h = Within(c, x); ShapeOf(h).type == "Sh")
                    solid.shells.push_back(ShellAt(h));
            body.solids.push_back(std::move(solid));
        } else if (t.type == "Sh")
            ShellAt(c);
        else if (t.type == "Fa")
            body.looseFaces.push_back({FaceAt(c), c.orientation == '-'});
        else if (t.type == "Ed")
            EdgeAt(c);
        else if (t.type != "Ve")
            for (const Child &x : t.children)
                Add(Within(c, x));
    }

    ReadBody BrepReader::Body() const {
        static Timer timing("planex brep body of file");
        Region timed(timing);
        return BrepBody(*this).Take();
    }

}
