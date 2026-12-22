// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <optional>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/brep/surfacemap.hpp"

namespace {

    Edge Linked(Edge e, uint32_t edge3d) {
        SetProps(e, ChangedProperties(PropsOf(e), [&](ShapeProperties &q) { q.edge3d = edge3d; }));
        return e;
    }

    Face Domain(const std::vector<Edge> &pictures) {
        Wire w;
        for (const Edge &e : pictures)
            w.Add(e);
        return Face(std::move(w));
    }

}

Shape3d CylinderTestShape(const AxisSystem &bottom, double r, double h, const std::optional<uint32_t> &leaveOut,
                          const std::vector<uint32_t> &flip, bool isSolid) {
    const AxisSystem top(bottom.Origin() + bottom.Normal() * h, bottom.Normal(), bottom.XDirection());
    const CylinderMap side{bottom, r};
    const Affine2 seam = side.Seams()[0];
    Shape3d shape;
    const Circle3d low{PlaneMap{bottom}, Circle({0.0, 0.0}, r)}, high{PlaneMap{top}, Circle({0.0, 0.0}, r)};
    const uint32_t v0 = shape.AddVertex(low.Start()), v1 = shape.AddVertex(high.Start());
    const uint32_t e0 = shape.Add(Edge3d{low, v0, v0}), e1 = shape.Add(Edge3d{high, v1, v1});
    const Line seamLine({0.0, 0.0}, {0.0, h});
    const uint32_t e2 = shape.Add(Edge3d{Line3d{side, seamLine}, v0, v1});
    shape.AddFace(Face3d(PlaneMap{bottom}, Domain({Linked(low.curve, e0)})));
    shape.AddFace(Face3d(PlaneMap{top}, Domain({Linked(high.curve, e1)})));
    const Vertex a = seam({0.0, 0.0}), b = seam({0.0, h});
    shape.AddFace(Face3d(side, Domain({Linked(Line({0.0, 0.0}, a), e0), Linked(Line(a, b), e2), Linked(Line(b, {0.0, h}), e1),
                                       Linked(seamLine.Reversed(), e2)})));
    Shell3d shell;
    for (const OrientedFace &o : {OrientedFace{0, true}, OrientedFace{1, false}, OrientedFace{2, false}})
        if (!leaveOut || o.face != *leaveOut)
            shell.faces.push_back({o.face, std::count(flip.begin(), flip.end(), o.face) ? !o.isReversed : o.isReversed});
    const uint32_t k = shape.AddShell(std::move(shell));
    if (isSolid)
        shape.AddSolid(Solid3d{{{k, false}}});
    return shape;
}

Shape3d TriangleTestShape(const std::vector<Vector3> &p, const std::vector<std::array<uint32_t, 3>> &triangles,
                          const std::vector<std::vector<uint32_t>> &shells, const std::optional<std::vector<std::vector<uint32_t>>> &solids,
                          const std::vector<std::pair<uint32_t, uint32_t>> &flip) {
    Shape3d shape;
    for (const Vector3 &q : p)
        shape.AddVertex(q);
    std::map<std::pair<uint32_t, uint32_t>, uint32_t> made;
    std::vector<AxisSystem> frames;
    for (const std::array<uint32_t, 3> &t : triangles) {
        const AxisSystem frame(p[t[0]], Cross(p[t[1]] - p[t[0]], p[t[2]] - p[t[0]]), p[t[1]] - p[t[0]]);
        std::vector<Edge> pictures;
        for (size_t k = 0; k < 3; ++k) {
            const uint32_t a = t[k], b = t[(k + 1) % 3];
            const Line picture(frame.ToHV(p[a]), frame.ToHV(p[b]));
            const std::pair<uint32_t, uint32_t> key = std::minmax(a, b);
            if (!made.count(key))
                made[key] = shape.Add(Edge3d{Line3d{PlaneMap{frame}, picture}, a, b});
            pictures.push_back(Linked(picture, made[key]));
        }
        shape.AddFace(Face3d(PlaneMap{frame}, Domain(pictures)));
        frames.push_back(frame);
    }
    for (uint32_t s = 0; s < (uint32_t)shells.size(); ++s) {
        Vector3 centre{};
        for (uint32_t f : shells[s])
            for (uint32_t v : triangles[f])
                centre = centre + p[v] * (1.0 / (3.0 * (double)shells[s].size()));
        Shell3d shell;
        for (uint32_t f : shells[s])
            shell.faces.push_back({f, (frames[f].Height(centre) > 0.0) != (std::count(flip.begin(), flip.end(), std::pair{s, f}) > 0)});
        shape.AddShell(std::move(shell));
        if (!solids)
            shape.AddSolid(Solid3d{{{s, false}}});
    }
    if (solids)
        for (const std::vector<uint32_t> &s : *solids) {
            Solid3d solid;
            for (uint32_t k : s)
                solid.shells.push_back({k, !solid.shells.empty()});
            shape.AddSolid(std::move(solid));
        }
    return shape;
}

// the cubic's inner poles lifted by lift / 0.75 off the face lift it by lift at its middle (its basis functions' sum there)
Shape3d FreeEdgeTestShape(const std::array<Vector3, 3> &p, double lift) {
    Shape3d shape;
    for (const Vector3 &q : p)
        shape.AddVertex(q);
    const AxisSystem frame(p[0], Cross(p[1] - p[0], p[2] - p[0]), p[1] - p[0]);
    const Vector3 up = frame.Normal() * (lift / 0.75);
    Curve<double, Vector3> free;
    free.poles = {p[0], p[0] + (p[1] - p[0]) * 0.1 + up, p[0] + (p[1] - p[0]) * 0.7 + up, p[1]};
    free.knots = {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
    std::vector<Edge> pictures;
    for (uint32_t k = 0; k < 3; ++k) {
        const uint32_t a = k, b = (k + 1) % 3;
        const Line picture(frame.ToHV(p[a]), frame.ToHV(p[b]));
        pictures.push_back(Linked(picture, k == 0 ? shape.Add(Edge3d{FreeSpline3d{free}, a, b}) : shape.Add(Edge3d{Line3d{PlaneMap{frame}, picture}, a, b})));
    }
    shape.AddFace(Face3d(PlaneMap{frame}, Domain(pictures)));
    shape.AddShell(Shell3d{{{0, false}}});
    return shape;
}

py::tuple ShapeOut(const Shape3d &s, const std::vector<double> &fractions) {
    static Timer timing("planex brep hook shape to Python");
    Region timed(timing);
    py::list vertices, edges, faces;
    for (const Vertex3d &v : s.Vertices())
        vertices.append(Tuple3(v.point));
    for (const Edge3d &e : s.Edges())
        std::visit([&](const auto &c) {
            py::list along;
            for (double t : fractions)
                along.append(Tuple3(c.PointAtFraction(t)));
            edges.append(py::make_tuple(e.start, e.end, Tuple3(c.Start()), Tuple3(c.End()), e.faces, along));
        }, e.curve);
    for (const Face3d &f : s.Faces()) {
        py::list pictures;
        for (const Edge &e : f.Domain().Edges().Edges())
            std::visit([&](const auto &c) {
                py::list along;
                for (double t : fractions)
                    along.append(Tuple3(ToXYZ(f.Map(), c.PointAtFraction(t))));
                const Properties &p = PropsOf(e);
                pictures.append(py::make_tuple(p && p->edge3d ? py::cast(*p->edge3d) : py::none(), Tuple2(c.Start()), Tuple2(c.End()), along));
            }, e);
        faces.append(py::make_tuple(f.Edges3d(), pictures));
    }
    py::list shells, solids;
    for (const Shell3d &h : s.Shells()) {
        py::list uses;
        for (const OrientedFace &o : h.faces)
            uses.append(py::make_tuple(o.face, o.isReversed));
        shells.append(uses);
    }
    for (const Solid3d &solid : s.Solids()) {
        py::list links;
        for (const OrientedShell &l : solid.shells)
            links.append(py::make_tuple(l.shell, l.isReversed));
        solids.append(links);
    }
    return py::make_tuple(vertices, edges, faces, shells, solids, s.Check());
}
