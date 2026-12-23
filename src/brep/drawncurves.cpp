// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/drawncurves.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>

#include "planex/boolean/cut.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/core/bbox.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    namespace {

        // the course is compared at its ends and fifteen points between
        constexpr int samples = 16;

        bool IsWithinRounding(const Vector3 &p, const Vector3 &q) { return Norm(p - q) <= ssi::PointRounding(Norm(q)); }

        // the point on the spline's exact curve next to p where Dot(n, .) is c: p lies off it by the approximation's tolerance
        Vertex OnExactCurve(const Spline &s, const Vertex &p, const Vertex &n, double c) {
            const Curve<double, Vertex> &curve = s.Segment();
            double t = s.ExactNearest(p).first;
            for (int k = 0; k < 8; ++k) {
                const double slope = Dot(n, curve.At(t, 1));
                if (!(std::abs(slope) > 0.0))
                    break;
                t = std::clamp(t - (Dot(n, curve.At(t)) - c) / slope, curve.First(), curve.Last());
            }
            return curve.At(t);
        }

    }

    std::vector<Edge> PiecesBetween(const Edge &picture, const std::vector<Line> &lines) {
        const double tol = Tol(LengthScaleOf(picture));
        std::vector<Vertex> cuts;
        for (const Line &line : lines) {
            const Vertex d = Normalized(line.End() - line.Start()), n{-d.y, d.x};
            std::visit([&](const auto &c) {
                ForEachPart(c, [&](const auto &part) {
                    for (Vertex x : CommonPoints(line, part, tol)) {
                        if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline>)
                            x = OnExactCurve(c, x, n, Dot(n, line.Start()));
                        if (!x.IsClose(StartOf(picture), tol) && !x.IsClose(EndOf(picture), tol) &&
                            std::none_of(cuts.begin(), cuts.end(), [&](const Vertex &y) { return x.IsClose(y, tol); }))
                            cuts.push_back(x);
                    }
                });
            }, picture);
        }
        return cuts.empty() ? std::vector<Edge>{picture} : Pieces(picture, cuts);
    }

    namespace {

        // the turns lie over each other in the plane, so each piece goes to the turn the map reads, by the angle about the tip
        std::vector<Edge> InTurnOf(const ConeMap &cone, const Edge &picture) {
            const double sine = std::sin(cone.halfAngle), turn = 2.0 * std::numbers::pi * sine, middle = -cone.windowMiddle * sine;
            const BBox box = BoxOf(picture);
            const double reach = 2.0 * std::max({Norm(Vertex{box.x0, box.y0}), Norm(Vertex{box.x1, box.y0}), Norm(Vertex{box.x0, box.y1}), Norm(Vertex{box.x1, box.y1})});
            std::vector<Line> rays;
            for (double a = 0.5 * turn; a < std::numbers::pi; a += turn)
                for (const double side : {-1.0, 1.0})
                    rays.emplace_back(Vertex{}, Vertex{std::cos(middle + side * a), std::sin(middle + side * a)} * reach);
            std::vector<Edge> out;
            for (const Edge &piece : PiecesBetween(picture, rays)) {
                const Vertex m = ExactPointAtFraction(piece, 0.5), axis{std::cos(middle), std::sin(middle)};
                const double turns = std::round(std::atan2(Cross(axis, m), Dot(axis, m)) / turn), back = -turns * turn;
                out.push_back(turns == 0.0 ? piece : Moved(piece, Affine2{{std::cos(back), -std::sin(back), std::sin(back), std::cos(back)}, {}}));
            }
            return out;
        }

        // across a seam that is a translation along u or v: cut where the face's own turn begins and each piece moved into it. A face that
        // goes more than once round (a band wound about a cylinder) takes the whole picture in every turn it reaches
        std::vector<Edge> InTurnOf(const Face3d &f, const Vertex &seam, const Edge &picture) {
            const double turn = Norm(seam);
            const Vertex d = seam * (1.0 / turn), across{-d.y, d.x};
            const auto range = [](const BBox &b, const Vertex &n) {
                const double p = Dot(n, Vertex{b.x0, b.y0}), q = Dot(n, Vertex{b.x1, b.y1});
                return std::pair{std::min(p, q), std::max(p, q)};
            };
            const auto [lo, hi] = range(f.Domain().Box(), d);
            const auto [from, to] = range(BoxOf(picture), d);
            std::vector<Edge> out;
            if (hi - lo > turn + Tol(turn)) {
                for (double k = std::ceil((lo - to) / turn); from + k * turn <= hi; ++k)
                    out.push_back(Moved(picture, Affine2::Translation(seam * k)));
                return out;
            }
            const double begin = hi - lo >= turn - Tol(turn) ? lo : 0.5 * (lo + hi - turn);
            const auto [side0, side1] = range(BoxOf(picture), across);
            std::vector<Line> lines;
            for (double k = std::floor((from - begin) / turn); begin + k * turn <= to; ++k)
                lines.emplace_back(d * (begin + k * turn) + across * (side0 - turn), d * (begin + k * turn) + across * (side1 + turn));
            for (const Edge &piece : PiecesBetween(picture, lines)) {
                const double turns = std::floor((Dot(d, ExactPointAtFraction(piece, 0.5)) - begin) / turn);
                out.push_back(turns == 0.0 ? piece : Moved(piece, Affine2::Translation(seam * -turns)));
            }
            return out;
        }

        // its picture is in lengths along two square directions, or in angles about one axis: two such maps of one surface differ by a motion
        bool IsPlainKind(const SurfaceMap &map) { return CreatorRank(map) <= 4; }

    }

    std::vector<Edge> InTurnOf(const Face3d &f, std::vector<Edge> pictures) {
        const auto each = [&](const auto &placed) {
            std::vector<Edge> next;
            for (const Edge &e : pictures)
                for (Edge &piece : placed(e))
                    next.push_back(std::move(piece));
            pictures = std::move(next);
        };
        if (const ConeMap *cone = std::get_if<ConeMap>(&f.Map()))
            each([&](const Edge &e) { return InTurnOf(*cone, e); });
        else
            for (const Affine2 &seam : Seams(f.Map()))
                each([&](const Edge &e) { return InTurnOf(f, seam.t, e); });
        return pictures;
    }

    DrawnCurve::DrawnCurve(const Shape3d &curves, uint32_t e)
        : edge(curves.Edges()[e]), ends{curves.Vertices()[edge.start].point, curves.Vertices()[edge.end].point} {}

    Vector3 DrawnCurve::PointAt(int k) const { return edge.PointAtFraction((double)k / samples); }

    // drawn on this very surface: its own picture where both maps read it alike, else moved by the motion between them, taken at its middle
    // from the two maps' directions there
    std::optional<Edge> DrawnCurve::Carried(const SurfaceMap &map) const {
        return std::visit([&](const auto &c) -> std::optional<Edge> {
            if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                return std::nullopt;
            else {
                const Edge picture = c.curve;
                const auto isOn = [&](const Edge &e, const auto &isAlike) {
                    for (int k = 0; k <= samples; ++k)
                        if (!isAlike(ToXYZ(map, ExactPointAtFraction(e, (double)k / samples)), PointAt(k)))
                            return false;
                    return true;
                };
                if (isOn(picture, [](const Vector3 &p, const Vector3 &q) { return p == q; }))
                    return picture;
                if (map.index() != c.map.index() || !IsPlainKind(map))
                    return std::nullopt;
                const Vertex m = ExactPointAtFraction(picture, 0.5), q = ToUV(map, PointAt(samples / 2));
                const SurfacePartials a = Partials(c.map, m), b = Partials(map, q);
                const double uu = Dot(b.u, b.u), vv = Dot(b.v, b.v);
                Affine2 g{{Dot(b.u, a.u) / uu, Dot(b.u, a.v) / uu, Dot(b.v, a.u) / vv, Dot(b.v, a.v) / vv}, {}};
                if (std::abs(std::abs(g.Det()) - 1.0) > ssi::PointRounding(0.0))
                    return std::nullopt;
                // a cone's pictures turn about the tip, their origin
                if (!std::holds_alternative<ConeMap>(map))
                    g.t = q - g(m);
                const Edge moved = Moved(picture, g);
                return isOn(moved, IsWithinRounding) ? std::optional(moved) : std::nullopt;
            }
        }, edge.curve);
    }

    // where it runs through a sphere's pole or a cone's tip, one point for every u: its pictures end there
    std::vector<double> DrawnCurve::PolesOn(const SurfaceMap &map) const {
        std::vector<Vector3> poles;
        if (const SphereMap *s = std::get_if<SphereMap>(&map))
            poles = {s->frame.Origin() + s->frame.Normal() * s->radius, s->frame.Origin() - s->frame.Normal() * s->radius};
        else if (const ConeMap *c = std::get_if<ConeMap>(&map))
            poles = {c->frame.Origin()};
        std::vector<double> out{0.0};
        for (const Vector3 &p : poles)
            if (const double t = edge.NearestFraction(p); t > 0.0 && t < 1.0 && IsWithinRounding(edge.PointAtFraction(t), p))
                out.push_back(t);
        out.push_back(1.0);
        std::sort(out.begin(), out.end());
        return out;
    }

    // a line or a circle that lies in a plane, cylinder, cone, sphere or torus to rounding and is a line or a circle in its (u, v) as well:
    // a ruling, a circle about the axis or of the tube, a meridian, and any in a plane
    std::optional<std::vector<Edge>> DrawnCurve::StraightOrRound(const SurfaceMap &map) const {
        if (!IsPlainKind(map) || !(edge.Round() || edge.IsLine()))
            return std::nullopt;
        const std::vector<double> at = PolesOn(map);
        std::vector<Edge> out;
        for (size_t k = 0; k + 1 < at.size(); ++k) {
            const std::optional<Edge> stretch = StraightOrRound(map, at[k], at[k + 1]);
            if (!stretch)
                return std::nullopt;
            out.push_back(*stretch);
        }
        return out;
    }

    std::optional<Edge> DrawnCurve::StraightOrRound(const SurfaceMap &map, double from, double to) const {
        const std::optional<Round3d> round = edge.Round();
        const auto pointAt = [&](int k) { return edge.PointAtFraction(from + (to - from) * k / samples); };
        // from the middle to both ends: at an end on a pole the u is the one the picture comes with
        constexpr int middle = samples / 2;
        std::array<Vertex, samples + 1> uv;
        uv[middle] = ToUV(map, pointAt(middle));
        for (int k = middle + 1; k <= samples; ++k)
            uv[(size_t)k] = NearestCopy(map, pointAt(k), uv[(size_t)k - 1]);
        for (int k = middle - 1; k >= 0; --k)
            uv[(size_t)k] = NearestCopy(map, pointAt(k), uv[(size_t)k + 1]);
        const auto isOn = [&](const Edge &e) {
            for (int k = 0; k <= samples; ++k)
                if (!IsWithinRounding(ToXYZ(map, PointAtFraction(e, (double)k / samples)), pointAt(k)))
                    return false;
            return true;
        };
        if (!(uv.front() == uv.back()))
            if (const Edge straight = Line(uv.front(), uv.back()); isOn(straight))
                return straight;
        if (!round || !(std::holds_alternative<PlaneMap>(map) || std::holds_alternative<ConeMap>(map)))
            return std::nullopt;
        const Vertex centre = std::holds_alternative<PlaneMap>(map) ? ToUV(map, round->center) : Vertex{};
        const bool isCcw = Cross(uv[0] - centre, uv[1] - centre) > 0.0;
        const bool isWhole = edge.start == edge.end && std::holds_alternative<PlaneMap>(map);
        const Edge drawn = isWhole ? Edge(Circle(centre, uv.front(), isCcw)) : Edge(Arc(uv.front(), uv.back(), centre, isCcw));
        return isOn(drawn) ? std::optional(drawn) : std::nullopt;
    }

    // within the band two faces' curves are joined by
    bool DrawnCurve::LiesIn(const SurfaceMap &map) const {
        for (int k = samples; k >= 0; --k)
            if (const Vector3 p = PointAt(k); !(Norm(ToXYZ(map, ToUV(map, p)) - p) <= ssi::fitTolerance))
                return false;
        return true;
    }

    // drawn on another surface that crosses this one along it: the picture of the two surfaces' cut, as a Boolean's, taken where the curve
    // lies on it (two surfaces at a glancing angle cut farther from it than it lies from both)
    std::optional<Edge> DrawnCurve::AsCut(const SurfaceMap &map) const {
        return std::visit([&](const auto &c) -> std::optional<Edge> {
            if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                return std::nullopt;
            else {
                if (edge.start == edge.end)
                    return std::nullopt;
                const std::optional<Edge> cut = ssi::CutPicture(map, c.map, map, c.map, Edge(c.curve), ends[0], ends[1], ToUV(map, PointAt(samples / 8)), ssi::fitTolerance);
                for (int k = samples / 4; cut && k < samples; k += samples / 4)
                    if (!(OffCourse(map, *cut, PointAt(k)) <= ssi::fitTolerance))
                        return std::nullopt;
                return cut;
            }
        }, edge.curve);
    }

    // in a plane its poles' pictures are the picture's poles
    std::optional<std::vector<Edge>> DrawnCurve::ByPoles(const PlaneMap &plane) const {
        Curve<double, Vertex> flat;
        flat.degree = inSpace->degree;
        flat.knots = inSpace->knots;
        flat.weights = inSpace->weights;
        for (const Vector3 &p : inSpace->poles) {
            flat.poles.push_back(plane.ToUV(p));
            if (!IsWithinRounding(plane.ToXYZ(flat.poles.back()), p))
                return std::nullopt;
        }
        std::vector<Edge> out;
        for (Spline &s : Spline::FromCurve(flat))
            out.emplace_back(std::move(s));
        return out;
    }

    // the pictures between the curve's knots one spline again, apart only where the curve may have a corner (a knot of full multiplicity;
    // an arc has none, its knots are where its rational pieces meet)
    std::optional<std::vector<Edge>> DrawnCurve::Fitted(const SurfaceMap &map) const {
        const std::optional<std::vector<Edge>> spans = ssi::CurvePicture(map, *inSpace, ToUV(map, ends[0]));
        if (!spans)
            return std::nullopt;
        std::vector<Edge> out;
        std::optional<Curve<double, Vertex>> run;
        std::vector<double> at;
        std::vector<Vertex> nodes;
        const auto close = [&] {
            out.push_back(Spline::FromNodes(*run, at, nodes).front());
            run.reset();
        };
        for (const Edge &span : *spans) {
            const Curve<double, Vertex> &c = std::get<Spline>(span).Segment();
            const bool isCorner = !edge.Round() && (size_t)std::count(inSpace->knots.begin(), inSpace->knots.end(), c.First()) >= inSpace->degree;
            if (run && isCorner)
                close();
            if (!run) {
                at = {c.First()};
                nodes = {c.poles.front()};
            }
            run = run ? run->Joined(c) : c;
            at.push_back(c.Last());
            nodes.push_back(c.poles.back());
        }
        close();
        return out;
    }

    std::optional<std::vector<Edge>> DrawnCurve::PicturesOn(const Face3d &f) {
        if (const std::optional<Edge> carried = Carried(f.Map()))
            return InTurnOf(f, {*carried});
        if (const std::optional<std::vector<Edge>> plain = StraightOrRound(f.Map()))
            return InTurnOf(f, *plain);
        if (!LiesIn(f.Map()))
            return std::nullopt;
        if (const std::optional<Edge> cut = AsCut(f.Map()))
            return InTurnOf(f, {*cut});
        if (!std::exchange(isSpaceCurveMade, true))
            inSpace = SpaceCurve(edge, ends);
        if (!inSpace)
            return std::nullopt;
        const PlaneMap *plane = std::get_if<PlaneMap>(&f.Map());
        std::optional<std::vector<Edge>> pictures = plane ? ByPoles(*plane) : std::nullopt;
        if (!pictures)
            pictures = Fitted(f.Map());
        return pictures ? std::optional(InTurnOf(f, *pictures)) : std::nullopt;
    }

    Shape3d CurvesInPlane(const Wire &w) {
        const SurfaceMap map = PlaneMap{w.Axes()};
        Shape3d out;
        for (const Edge &e : w.Edges()) {
            const Curve3d curve = std::visit([&](const auto &x) -> Curve3d { return Mapped<std::decay_t<decltype(x)>>{map, x}; }, e);
            const uint32_t start = out.AddVertex(ToXYZ(map, StartOf(e))), end = IsClosedEdge(e) ? start : out.AddVertex(ToXYZ(map, EndOf(e)));
            out.Add(Edge3d{curve, start, end, {}, planex2d::Carried(PropsOf(e))});
        }
        return out;
    }

    CurveImprint ImprintedAlong(const Shape3d &a, const Shape3d &curves, const std::string &call) {
        static Timer timing("planex brep imprint curves");
        Region timed(timing);
        a.RefuseInner(call);
        CurveImprint out{a, {}, {}};
        out.shape.ForgetCuts();
        std::vector<FaceCurve> drawn;
        for (uint32_t k = 0; k < (uint32_t)curves.Edges().size(); ++k) {
            DrawnCurve curve(curves, k);
            const BBox3 box = curve.Box();
            const Properties number = ChangedProperties(nullptr, [&](ShapeProperties &q) { q.cut = k; });
            bool isOnFace = false;
            for (uint32_t f = 0; f < (uint32_t)a.Faces().size(); ++f) {
                const Face3d &face = a.Faces()[f];
                if (!face.Box().Overlaps(box, ssi::fitTolerance))
                    continue;
                const std::optional<std::vector<Edge>> pictures = curve.PicturesOn(face);
                if (!pictures && curve.LiesIn(face.Map()))
                    throw std::invalid_argument(call + ": the curve " + curves.EdgeText(k) + " lies in face " + a.FaceText(f) +
                                                " but is not drawn on it yet (it runs through a sphere's pole or a cone's tip, or past the face's surface)");
                if (!pictures)
                    continue;
                isOnFace = true;
                for (Edge e : *pictures) {
                    SetProps(e, number);
                    drawn.push_back({f, std::move(e), FaceCurve::Kind::Drawn});
                }
            }
            if (!isOnFace)
                out.missed.push_back(k);
        }
        if (drawn.empty())
            return out;
        out.made = out.shape.Imprint(drawn);
        std::map<uint32_t, uint32_t> curveOf;
        for (const Face3d &f : out.shape.Faces())
            for (const Edge &e : f.Domain().Edges().Edges())
                if (const Properties &q = PropsOf(e); q && q->edge3d && q->cut)
                    curveOf.emplace(*q->edge3d, *q->cut);
        for (const uint32_t e : out.made) {
            const Edge3d &curve = curves.Edges()[curveOf.at(e)];
            out.shape.SetEdgeProps(e, curve.props);
            // a vertex the curve brought: within the band its end was put on the face by
            for (const uint32_t v : {out.shape.Edges()[e].start, out.shape.Edges()[e].end})
                for (const uint32_t end : {curve.start, curve.end})
                    if (!out.shape.Vertices()[v].props && Norm(out.shape.Vertices()[v].point - curves.Vertices()[end].point) <= 2.0 * ssi::fitTolerance)
                        out.shape.SetVertexProps(v, curves.Vertices()[end].props);
        }
        out.shape.ForgetCuts();
        return out;
    }

    std::vector<SplitPiece> PiecesAlong(const CurveImprint &imprint, const std::string &call) {
        const Shape3d &s = imprint.shape;
        std::vector<SplitPiece> out;
        std::vector<bool> isOfSolid(s.Shells().size(), false);
        for (uint32_t k = 0; k < (uint32_t)s.Solids().size(); ++k) {
            for (const OrientedShell &l : s.Solids()[k].shells)
                isOfSolid[l.shell] = true;
            out.push_back({SolidsOf(s, {k}, call), k, 0, {}});
        }
        for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h)
            if (!isOfSolid[h])
                for (const Shell3d &piece : s.Pieces(s.Shells()[h], imprint.made)) {
                    std::vector<bool> isDropped(s.Faces().size(), true);
                    for (const OrientedFace &o : piece.faces)
                        isDropped[o.face] = false;
                    out.push_back({Shape3dBuilder(s, call, isDropped).Build(), (uint32_t)s.Solids().size() + h, 0, {}});
                }
        return out;
    }

}
