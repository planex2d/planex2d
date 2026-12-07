// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/project.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>

#include <TopoDS_Iterator.hxx>

namespace planex2d {

    Properties PropertiesOf(const TopoDS_Shape &s) {
        if (!netgen::OCCGeometry::HaveProperties(s))
            return nullptr;
        const netgen::ShapeProperties &p = netgen::OCCGeometry::GetProperties(s);
        return ChangedProperties(nullptr, [&](ShapeProperties &q) {
            q.name = ReadName(p.name);
            // netgen's default maxh means none
            if (p.maxh < 1e99)
                q.maxh = p.maxh;
            if (p.hpref > 0.0)
                q.hpref = p.hpref;
            // netgen's default layer 1 means none
            if (p.layer != 1)
                q.layer = p.layer;
            if (s.ShapeType() == TopAbs_FACE)
                q.quad_dominated = p.quad_dominated;
            if (p.col)
                q.col = std::array<double, 4>{(*p.col)[0], (*p.col)[1], (*p.col)[2], (*p.col)[3]};
        });
    }

    Numbering::Numbering(const TopoDS_Shape &shape, TopAbs_ShapeEnum kind) {
        TopExp::MapShapes(shape, kind, map);
        first.assign((size_t)map.Extent(), 0);
        std::vector<bool> seen(first.size(), false);
        size_t k = 0;
        for (TopExp_Explorer x(shape, kind); x.More(); x.Next(), ++k) {
            const size_t m = (size_t)map.FindIndex(x.Current()) - 1;
            if (!seen[m]) {
                seen[m] = true;
                first[m] = k;
            }
        }
    }

    // the curve's ends on start and end: an OCC edge's curve misses its vertices by up to the edge's tolerance (5e-6 for a
    // section curve), and a spline's curve must run through its own ends, as planex cuts with the curve near them (a clamped
    // B-spline ends at its end poles; a periodic one has none)
    static std::vector<Spline> ProjectedSpline(const Handle(Geom_Curve) &g, double f, double l, const AxisSystem &axes, const Vertex &start,
                                               const Vertex &end) {
        Handle(Geom_BSplineCurve) bs = GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(g, f, l));
        TColgp_Array1OfPnt2d poles(1, bs->NbPoles());
        for (int k = 1; k <= bs->NbPoles(); ++k) {
            const Vertex p = axes.ToHV(Vector3Of(bs->Pole(k).XYZ()));
            poles.SetValue(k, gp_Pnt2d(p.x, p.y));
        }
        if (!bs->IsPeriodic()) {
            poles.SetValue(1, gp_Pnt2d(start.x, start.y));
            poles.SetValue(poles.Upper(), gp_Pnt2d(end.x, end.y));
        }
        Handle(Geom2d_BSplineCurve) flat =
            bs->IsRational() ? new Geom2d_BSplineCurve(poles, *bs->Weights(), bs->Knots(), bs->Multiplicities(),
                                                       bs->Degree(), bs->IsPeriodic())
                             : new Geom2d_BSplineCurve(poles, bs->Knots(), bs->Multiplicities(), bs->Degree(), bs->IsPeriodic());
        return Spline::FromCurve(CurveOf(flat));
    }

    static Properties VertexProperties(const TopoDS_Vertex &v, const Numbering *vertices) {
        if (v.IsNull())
            return nullptr;
        if (!vertices)
            return PropertiesOf(v);
        return ChangedProperties(PropertiesOf(v), [&](ShapeProperties &q) { q.id = vertices->Id("Vertex", v); });
    }

    class EdgeProjection {
        public:
            EdgeProjection(const TopoDS_Edge &edge, const AxisSystem &axes, const Properties &props, const Numbering *vertices)
                : edge(edge), axes(axes), props(props), c(edge), t0(c.FirstParameter()), t1(c.LastParameter()) {
                TopExp::Vertices(edge, first, last);
                firstProps = VertexProperties(first, vertices);
                lastProps = VertexProperties(last, vertices);
                for (int k = 0; k <= count; ++k)
                    samples.push_back(HV(c.Value(k == count ? t1 : t0 + (t1 - t0) * k / count)));
                // the ends from the vertices: exact, and shared with the neighbouring edges
                start = first.IsNull() ? samples.front() : HV(BRep_Tool::Pnt(first));
                end = last.IsNull() ? samples.back() : HV(BRep_Tool::Pnt(last));
            }

            ProjectedEdge Projected() {
                if (!AddFlat() && !AddCircle())
                    AddSplines();
                return std::move(out);
            }

        private:
            static constexpr int count = 64;
            // OCC's model precision: what is closer counts as the same point
            const double tol = Precision::Confusion();
            const TopoDS_Edge &edge;
            const AxisSystem &axes;
            const Properties &props;
            BRepAdaptor_Curve c;
            const double t0, t1;
            TopoDS_Vertex first, last;
            Properties firstProps, lastProps;
            std::vector<Vertex> samples;
            Vertex start, end;
            ProjectedEdge out;

            Vertex HV(const gp_Pnt &p) const { return axes.ToHV(Vector3Of(p.XYZ())); }

            void Add(Edge e) {
                SetProps(e, props);
                if ((firstProps || lastProps) && !IsClosedEdge(e)) {
                    const Vertex s = HV(BRep_Tool::Pnt(first.IsNull() ? last : first));
                    const Vertex t = HV(BRep_Tool::Pnt(last.IsNull() ? first : last));
                    std::visit([&](auto &x) {
                        x.ends = MakeEnds(x.Start().IsClose(s, tol) ? firstProps : x.Start().IsClose(t, tol) ? lastProps : nullptr,
                                          x.End().IsClose(t, tol) ? lastProps : x.End().IsClose(s, tol) ? firstProps : nullptr);
                    }, e);
                }
                out.edges.push_back(std::move(e));
            }

            Vertex Farthest(const Vertex &from) const {
                return *std::max_element(samples.begin(), samples.end(), [&](const Vertex &a, const Vertex &b) {
                    return Norm(a - from) < Norm(b - from);
                });
            }

            // flat: all of the projection within tol of the line through its two farthest samples
            bool AddFlat() {
                const Vertex a = Farthest(samples.front()), b = Farthest(a);
                if (Norm(b - a) <= tol) {
                    out.point = (a + b) * 0.5;
                    return true;
                }
                const Vertex u = Normalized(b - a);
                if (!std::all_of(samples.begin(), samples.end(), [&](const Vertex &p) { return std::abs(Cross(u, p - a)) <= tol; }))
                    return false;
                // another flat curve (a loft's straight seam is a B-spline) between its farthest samples, run the way the edge
                // runs: the pre-split takes a piece's start for the edge's first corner
                if (c.GetType() == GeomAbs_Line)
                    Add(Line(start, end));
                else if (Norm(a - start) <= Norm(b - start))
                    Add(Line(a, b));
                else
                    Add(Line(b, a));
                return true;
            }

            bool AddCircle() {
                if (c.GetType() != GeomAbs_Circle)
                    return false;
                const gp_Circ circle = c.Circle();
                const double along = circle.Axis().Direction().XYZ().Dot(ToOCC(axes.Normal()));
                if (!(std::abs(std::abs(along) - 1.0) <= Precision::Angular()))
                    return false;
                const Vertex center = HV(circle.Location());
                const bool ccw = along > 0.0;
                if (t1 - t0 >= 2.0 * std::numbers::pi - Precision::Angular())
                    Add(Circle(center, start, ccw));
                else
                    Add(Arc(start, end, center, ccw));
                return true;
            }

            void AddSplines() {
                double f, l;
                Handle(Geom_Curve) g = BRep_Tool::Curve(edge, f, l);
                try {
                    std::vector<Spline> pieces = ProjectedSpline(g, f, l, axes, start, end);
                    // the ends exactly on the vertices, so that neighbouring edges meet exactly, and a closed curve's on its one
                    // vertex, so that it closes (a section curve of a loft closes only within the edge's tolerance)
                    pieces.front().Trim(start, pieces.front().End());
                    pieces.back().Trim(pieces.back().Start(), end);
                    for (Spline &piece : pieces)
                        Add(std::move(piece));
                } catch (const Standard_Failure &e) {
                    Warning() << "projection of an edge failed, left out: " << e.GetMessageString();
                } catch (const std::runtime_error &e) {
                    Warning() << "projection of an edge failed, left out: " << e.what();
                }
            }
    };

    ProjectedEdge ProjectEdge(const TopoDS_Edge &edge, const AxisSystem &axes, const Properties &props,
                              const Numbering *vertices) {
        return EdgeProjection(edge, axes, props, vertices).Projected();
    }

    namespace {

        // an OCC edge of a wire in the plane: its pieces in the edge's own direction, and the vertices the wire runs it from and to
        struct RunEdge {
            TopoDS_Edge edge;
            EdgeList pieces;
            TopoDS_Vertex from, to;
            bool reversed;

            Vertex Start() const { return reversed ? EndOf(pieces.back()) : StartOf(pieces.front()); }
            Vertex End() const { return reversed ? StartOf(pieces.front()) : EndOf(pieces.back()); }
            double Length() const {
                double length = 0.0;
                for (const Edge &e : pieces)
                    length += LengthOf(e);
                return length;
            }
            void MoveStart(const Vertex &to) {
                std::visit([&](auto &x) {
                    using T = std::decay_t<decltype(x)>;
                    if constexpr (std::is_same_v<T, Spline>)
                        reversed ? x.Trim(x.Start(), to) : x.Trim(to, x.End());
                    else if constexpr (!std::is_same_v<T, Circle>)
                        reversed ? x.template Trim<true>(x.Start(), to) : x.template Trim<true>(to, x.End());
                }, reversed ? pieces.back() : pieces.front());
            }
        };

        // two edges that end on different OCC vertices no farther apart than OCC lets them be (the larger tolerance) meet: the
        // later one's end moves onto the earlier one's, by the gap measured, without a message; a gap at least as long as the
        // edge it moves would collapse that edge
        void JoinGap(const RunEdge &a, RunEdge &b) {
            if (a.to.IsNull() || b.from.IsNull() || a.to.IsSame(b.from))
                return;
            const Vertex at = a.End();
            const double gap = Norm(b.Start() - at);
            if (gap == 0.0 || gap > std::max(BRep_Tool::Tolerance(a.to), BRep_Tool::Tolerance(b.from)))
                return;
            if (gap >= b.Length()) {
                const std::string id = IdOf(b.edge);
                throw std::invalid_argument("FromOCC: the edge " + (id.empty() ? std::string("at ") + PointText(at) : id) + ", " +
                                            SolvedText(b.Length()) + " long, is shorter than the gap of " + SolvedText(gap) +
                                            " to the edge before it, which OCC's tolerance closes: closing it would collapse the edge");
            }
            b.MoveStart(at);
        }

    }

    // wire by wire in the order and senses the wire stores (OCC's wire explorer skips an edge where two vertices lie within
    // tolerance of one end), the gaps OCC's tolerance closes joined; an edge shorter than OCC's precision is a point and
    // joins nothing. sources: per 2D edge the OCC edge it comes from, forward (its pieces run that way)
    Wire ProjectedFaceEdges(const TopoDS_Face &face, const AxisSystem &axes, std::vector<TopoDS_Edge> *sources) {
        Wire w(axes);
        for (TopExp_Explorer x(face, TopAbs_WIRE); x.More(); x.Next()) {
            std::vector<RunEdge> run;
            for (TopoDS_Iterator e(x.Current(), false); e.More(); e.Next()) {
                const TopoDS_Edge &edge = TopoDS::Edge(e.Value());
                if (!BRep_Tool::Degenerated(edge))
                    run.push_back({edge, ProjectEdge(edge, axes, PropertiesOf(edge)).edges, TopExp::FirstVertex(edge, true),
                                   TopExp::LastVertex(edge, true), edge.Orientation() == TopAbs_REVERSED});
            }
            std::erase_if(run, [](const RunEdge &r) { return r.pieces.empty(); });
            for (size_t k = 0; k < run.size(); ++k)
                JoinGap(run[k], run[(k + 1) % run.size()]);
            for (RunEdge &r : run)
                for (Edge &piece : r.pieces) {
                    w.Add(std::move(piece));
                    if (sources)
                        sources->push_back(TopoDS::Edge(r.edge.Oriented(TopAbs_FORWARD)));
                }
        }
        return w;
    }

    // the 2D curves decide only the sense of a loop: positive counterclockwise about the axes' normal, negative clockwise
    double SignedAreaOf(const TopoDS_Wire &loop, const AxisSystem &axes) {
        double area = 0.0;
        std::optional<Vertex> o;
        for (TopoDS_Iterator e(loop); e.More(); e.Next()) {
            const double sense = e.Value().Orientation() == TopAbs_REVERSED ? -1.0 : 1.0;
            for (const Edge &x : ProjectEdge(TopoDS::Edge(e.Value().Oriented(TopAbs_FORWARD)), axes, nullptr).edges) {
                if (!o)
                    o = StartOf(x);
                area += sense * SignedArea(x, *o);
            }
        }
        return area;
    }

    std::vector<ProjectedPoint> PointsOffEdges(std::vector<ProjectedPoint> points, const Wire &w, double tol) {
        const std::vector<Vertex> known = w.Endpoints();
        const std::optional<Grid> grid = known.empty() ? std::nullopt : std::optional<Grid>(Grid::Of(known, tol));
        std::vector<ProjectedPoint> out;
        for (ProjectedPoint &p : points) {
            bool seen = std::any_of(out.begin(), out.end(), [&](const ProjectedPoint &q) { return q.p.IsClose(p.p, tol); });
            if (grid)
                grid->ForNear(p.p, [&](size_t k) { seen = seen || known[k].IsClose(p.p, tol); });
            if (!seen)
                out.push_back(std::move(p));
        }
        return out;
    }

    Projection Project(const TopoDS_Shape &shape, const AxisSystem &axes, bool ids) {
        const gp_XYZ origin = ToOCC(axes.Origin()), normal = ToOCC(axes.Normal());
        const double tol = PointTolerance(shape);
        Projection out{Wire(axes), {}};
        const Numbering edges(shape, TopAbs_EDGE), vertices(shape, TopAbs_VERTEX);
        std::vector<std::pair<double, Edge>> projected;
        for (int i = 1; i <= edges.map.Extent(); ++i) {
            const TopoDS_Edge &edge = TopoDS::Edge(edges.map(i));
            if (BRep_Tool::Degenerated(edge))
                continue;
            const std::optional<std::string> id = ids ? std::optional(edges.Id("Edge", edge)) : std::nullopt;
            const Properties props = id ? ChangedProperties(PropertiesOf(edge), [&](ShapeProperties &q) { q.id = id; }) : PropertiesOf(edge);
            BRepAdaptor_Curve c(edge);
            const double height = (c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ() - origin).Dot(normal);
            ProjectedEdge p = ProjectEdge(edge, axes, props, ids ? &vertices : nullptr);
            if (p.point)
                out.points.push_back({*p.point, NameOf(props), id});
            for (Edge &e : p.edges)
                projected.emplace_back(height, std::move(e));
        }
        for (TopExp_Explorer v(shape, TopAbs_VERTEX, TopAbs_EDGE); v.More(); v.Next())
            out.points.push_back({axes.ToHV(Vector3Of(BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).XYZ())), NameOf(PropertiesOf(v.Current())),
                                  ids ? std::optional(vertices.Id("Vertex", v.Current())) : std::nullopt});
        // the edge nearest to a viewer on the normal's side comes first, its properties win where edges fall together
        std::stable_sort(projected.begin(), projected.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
        for (auto &[height, e] : projected)
            out.wire.Add(std::move(e));
        ArrangeProjected(out.wire, tol);
        // a point at a vertex of the projected edges adds nothing (the side edges of a prism seen end-on)
        out.points = PointsOffEdges(std::move(out.points), out.wire, tol);
        return out;
    }

}
