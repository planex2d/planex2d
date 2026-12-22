// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/curvefeatures3d.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>

#include "planex/brep/freecurves.hpp"
#include "planex/brep/picturerun.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/core/config.hpp"
#include "planex/curves/spline.hpp"

namespace planex2d {

    namespace {

        // one curve at the corner: fromCorner a length along it from the corner
        struct CornerSide {
            const Edge3d &edge;
            bool isEnd;
            double length;

            double Share(double fromCorner) const { return isEnd ? 1.0 - fromCorner / length : fromCorner / length; }
            Vector3 Point(double fromCorner) const { return edge.PointAlong(Share(fromCorner)); }
            // the unit tangent away from the corner
            Vector3 Away(double fromCorner) const { return edge.TangentAlong(Share(fromCorner)) * (isEnd ? -1.0 : 1.0); }
        };

    }

    RoundedCorner CornerRounded(const Edge3d &a, const std::array<Vector3, 2> &endsA, const Edge3d &b, const std::array<Vector3, 2> &endsB,
                                const Vector3 &corner, double r, bool curvature) {
        const CornerSide sa{a, Norm(endsA[1] - corner) <= curveConfusion, a.Length()}, sb{b, Norm(endsB[1] - corner) <= curveConfusion, b.Length()};
        const Vector3 in = sa.Away(0.0) * -1.0, out = sb.Away(0.0);
        const double turn = AngleBetween(in, out);
        if (turn <= curveAngular || turn >= std::numbers::pi - curveAngular)
            throw std::invalid_argument("Fillet: the curves run straight on or turn back at the corner, which has nothing to round");
        const Vector3 normal = Normalized(Cross(in, out)), e1 = in, e2 = Cross(normal, e1);
        const auto miss = [&](double da, double db) {
            const Vector3 d = sa.Point(da) + Cross(normal, sa.Away(da) * -1.0) * r - sb.Point(db) - Cross(normal, sb.Away(db)) * r;
            return std::array<double, 3>{Dot(d, e1), Dot(d, e2), Dot(d, normal)};
        };
        // OCC's steps: its finite differences 1e-7 of the curves' lengths, its stop at 1e-10 of r
        double da = r * std::tan(0.5 * turn), db = da;
        const double h = 1e-7 * (sa.length + sb.length);
        for (int k = 0; k < 50; ++k) {
            const std::array<double, 3> f = miss(da, db);
            if (std::abs(f[0]) + std::abs(f[1]) <= 1e-10 * r)
                break;
            const std::array<double, 3> fa = miss(da + h, db), fb = miss(da, db + h);
            const double j00 = (fa[0] - f[0]) / h, j10 = (fa[1] - f[1]) / h, j01 = (fb[0] - f[0]) / h, j11 = (fb[1] - f[1]) / h;
            const double det = j00 * j11 - j01 * j10;
            if (std::abs(det) <= 1e-300)
                break;
            da -= (j11 * f[0] - j01 * f[1]) / det;
            db -= (j00 * f[1] - j10 * f[0]) / det;
        }
        const std::array<double, 3> f = miss(da, db);
        if (!(da > 0.0 && db > 0.0 && da < sa.length && db < sb.length) || std::abs(f[0]) + std::abs(f[1]) > 1e-7 * r)
            throw std::invalid_argument("Fillet: the radius " + NumberText(r) + " does not fit at the corner");
        if (!curvature && std::abs(f[2]) > curveConfusion)
            throw std::invalid_argument("Fillet: the curves leave the corner's plane, so no arc touches both; px.Curvature blends them");
        const Vector3 pa = sa.Point(da), pb = sb.Point(db), ta = sa.Away(da) * -1.0, tb = sb.Away(db);
        const double fa = a.FractionAtLength(sa.Share(da)), fb = b.FractionAtLength(sb.Share(db));
        return RoundedCorner{sa.isEnd ? PieceOf(a, 0.0, fa, nullptr, &pa) : PieceOf(a, fa, 1.0, &pa, nullptr),
                          sb.isEnd ? PieceOf(b, 0.0, fb, nullptr, &pb) : PieceOf(b, fb, 1.0, &pb, nullptr),
                          curvature ? FreeConnect(pa, ta, a.CurvatureAlong(sa.Share(da)), pb, tb, b.CurvatureAlong(sb.Share(db)), true, 1.0, 1.0)
                                    : Curve3d(FreeArcLeaving(pa, ta, pb)),
                          sa.isEnd ? std::array{endsA[0], pa} : std::array{pa, endsA[1]},
                          sb.isEnd ? std::array{endsB[0], pb} : std::array{pb, endsB[1]},
                          {pa, pb}};
    }

    namespace {

        Curve<double, Vector3> Lifted(const Curve<double, Vertex> &c) {
            Curve<double, Vector3> out;
            out.degree = c.degree;
            out.knots = c.knots;
            out.weights = c.weights;
            for (const Vertex &p : c.poles)
                out.poles.push_back({p.x, p.y, 0.0});
            return out;
        }

        // the picture (from its start) and the added piece (away from its end) as one spline, each an equal part of its parameter
        Spline JoinedPicture(const Edge &picture, const Edge &added, bool atEnd) {
            const Curve<double, Vector3> c = Lifted(PlaneCurveOf(picture)), x = Lifted(PlaneCurveOf(added)), joined = atEnd ? JoinedCurveOf({c, x}) : JoinedCurveOf({x.Reversed(), c});
            Curve<double, Vertex> flat;
            flat.degree = joined.degree;
            flat.knots = joined.knots;
            flat.weights = joined.weights;
            for (const Vector3 &p : joined.poles)
                flat.poles.push_back({p.x, p.y});
            std::vector<Spline> pieces = Spline::FromCurve(flat);
            if (pieces.size() != 1)
                throw std::invalid_argument("Extend: the longer curve's picture fell into " + std::to_string(pieces.size()) + " pieces");
            return pieces.front();
        }

        ExtendedCurve ExtendedOnFace(const Edge3d &e, bool atEnd, double length, bool curvature, bool asFarAs) {
            return std::visit([&](const auto &c) -> ExtendedCurve {
                using C = std::decay_t<decltype(c)>;
                if constexpr (std::is_same_v<C, FreeSpline3d>)
                    throw std::logic_error("Extend: a free curve has no face");
                else {
                    const PictureRun run = PictureRun::From(c.map, Edge(c.curve), atEnd, curvature);
                    const double added = run.ReachOf(length, asFarAs);
                    const Vertex far = run.At(added);
                    const Vector3 at = ToXYZ(c.map, far);
                    if constexpr (std::is_same_v<C, Line3d>)
                        return {Line3d{c.map, atEnd ? Line(c.curve.Start(), far) : Line(far, c.curve.End())}, at,
                                (atEnd ? c.curve.Length() : added) / (c.curve.Length() + added)};
                    else if constexpr (std::is_same_v<C, Arc3d>)
                        if (curvature) {
                            const double was = c.curve.Sweep(), more = added / c.curve.Radius();
                            if (was + more >= 2.0 * std::numbers::pi - curveAngular)
                                throw std::invalid_argument("Extend: the arc would close on itself");
                            return {Arc3d{c.map, Arc(atEnd ? c.curve.Start() : far, atEnd ? far : c.curve.End(), c.curve.Center(), c.curve.CCW())}, at,
                                    (atEnd ? was : more) / (was + more)};
                        }
                    return {Spline3d{c.map, JoinedPicture(Edge(c.curve), run.Piece(added), atEnd)}, at, 0.5};
                }
            }, e.curve);
        }

    }

    ExtendedCurve Extended(const Edge3d &e, const std::array<Vector3, 2> &ends, bool atEnd, double length, bool curvature, bool asFarAs) {
        // a full turn is never reached by a search
        constexpr double shortOfClosing = 0.999;
        const Vector3 end = ends[atEnd];
        if (e.IsLine()) {
            const Vector3 far = end + (atEnd ? e.TangentAlong(1.0) : e.TangentAlong(0.0) * -1.0) * length;
            const double was = e.Length();
            return {FreeLine(atEnd ? ends[0] : far, atEnd ? far : ends[1]), far, (atEnd ? was : length) / (was + length)};
        }
        if (const std::optional<Round3d> round = e.Round(); round && curvature) {
            const double turn = std::min(length, asFarAs ? round->radius * (2.0 * std::numbers::pi - round->sweep) * shortOfClosing : length) / round->radius;
            if (round->sweep + turn >= 2.0 * std::numbers::pi - curveAngular)
                throw std::invalid_argument("Extend: the arc would close on itself");
            const double t = atEnd ? round->sweep + turn : -turn;
            const Vector3 p = round->center + (round->u * std::cos(t) + Cross(round->axis, round->u) * std::sin(t)) * round->radius;
            return {FreeArcAbout(round->center, round->axis, atEnd ? ends[0] : p, atEnd ? p : ends[1]), p, (atEnd ? round->sweep : turn) / (round->sweep + turn)};
        }
        const std::optional<Curve<double, Vector3>> c = ExactSpaceCurve(e, ends);
        if (!c)
            return ExtendedOnFace(e, atEnd, length, curvature, asFarAs);
        const double u = atEnd ? c->Last() : c->First();
        const Vector3 d1 = c->At(u, 1), d2 = c->At(u, 2), out = Normalized(d1) * (atEnd ? 1.0 : -1.0);
        const Vector3 k = (d2 - out * Dot(d2, out)) * (1.0 / Dot(d1, d1));
        const auto joined = [&](const Curve3d &added, const Vector3 &far) {
            const Curve<double, Vector3> x = *Edge3d{added, 0, 1}.Nurbs(end, far);
            return ExtendedCurve{FreeSpline3d{atEnd ? JoinedCurveOf({*c, x}) : JoinedCurveOf({x.Reversed(), *c})}, far, 0.5};
        };
        if (!curvature || Norm(k) <= curveConfusion) {
            const Vector3 far = end + out * length;
            return joined(FreeLine(end, far), far);
        }
        const double radius = 1.0 / Norm(k), whole = 2.0 * std::numbers::pi * radius, turn = std::min(length, asFarAs ? whole * shortOfClosing : length) / radius;
        if (turn >= 2.0 * std::numbers::pi - curveAngular)
            throw std::invalid_argument("Extend: the arc would close on itself");
        const Vector3 toCentre = k * radius, centre = end + toCentre * radius;
        const Vector3 far = centre + (out * std::sin(turn) - toCentre * std::cos(turn)) * radius;
        return joined(FreeArcAbout(centre, Normalized(Cross(out, toCentre)), end, far), far);
    }

    // a cut within the last bits of the old end is no hit: the target there is where the curve starts from
    ExtendedCurve CutBack(const ExtendedCurve &longer, const Vector3 &end, bool atEnd, const std::vector<CurveCut> &cuts) {
        const double tol = Tol(Norm(end) + Norm(longer.far));
        std::optional<CurveCut> hit;
        for (const CurveCut &c : cuts)
            if ((atEnd ? c.at > longer.joint : c.at < longer.joint) && Norm(c.point - end) > tol && (!hit || (atEnd ? c.at < hit->at : c.at > hit->at)))
                hit = c;
        if (!hit)
            throw std::invalid_argument("Extend: the curve extended meets its target nowhere");
        const Edge3d e{longer.curve, 0, 1};
        return {atEnd ? PieceOf(e, 0.0, hit->at, nullptr, &hit->point) : PieceOf(e, hit->at, 1.0, &hit->point, nullptr), hit->point,
                atEnd ? longer.joint / hit->at : (longer.joint - hit->at) / (1.0 - hit->at)};
    }

    namespace {

        Curve3d EndsMoved(const Edge3d &e, const std::array<Vector3, 2> &from, const std::array<Vector3, 2> &to, const std::string &named) {
            const bool isLine = e.IsLine();
            if ((isLine || e.Round()) && to[0] == to[1])
                throw std::invalid_argument(named + " is shorter than tol=, so both its ends fall on one point; leave it out or give a smaller tol=");
            if (isLine)
                return FreeLine(to[0], to[1]);
            if (e.Round())
                return FreeArcThrough(to[0], e.Midpoint(), to[1]);
            std::optional<Curve<double, Vector3>> c = SpaceCurve(e, from);
            if (!c)
                throw std::invalid_argument(named + " lies on a fillet's surface, where its end is not moved yet");
            c->poles.front() = to[0];
            c->poles.back() = to[1];
            return FreeSpline3d{*c};
        }

    }

    Shape3d EndsJoinedWithin(const Shape3d &curves, double tol, const std::string &call) {
        const std::vector<Vertex3d> &olds = curves.Vertices();
        std::vector<bool> isFixed(olds.size(), false);
        for (const Edge3d &e : curves.Edges())
            if (e.start == e.end)
                isFixed[e.start] = true;
        Shape3d out;
        std::vector<uint32_t> vertexOf(olds.size());
        for (uint32_t v = 0; v < (uint32_t)olds.size(); ++v) {
            std::optional<uint32_t> near;
            for (uint32_t k = 0; k < (uint32_t)out.Vertices().size(); ++k) {
                const auto off = [&](uint32_t at) { return Norm(out.Vertices()[at].point - olds[v].point); };
                if (off(k) <= (isFixed[v] ? 0.0 : tol) && (!near || off(k) < off(*near)))
                    near = k;
            }
            if (!near) {
                near = out.AddVertex(olds[v].point);
                out.SetVertexProps(*near, olds[v].props);
                out.SetVertexTolerance(*near, olds[v].tolerance);
            }
            vertexOf[v] = *near;
        }
        for (uint32_t k = 0; k < (uint32_t)curves.Edges().size(); ++k) {
            const Edge3d &e = curves.Edges()[k];
            const std::array<Vector3, 2> from{olds[e.start].point, olds[e.end].point}, to{out.Vertices()[vertexOf[e.start]].point, out.Vertices()[vertexOf[e.end]].point};
            out.Add(Edge3d{from == to ? e.curve : EndsMoved(e, from, to, call + ": curve " + std::to_string(k + 1)), vertexOf[e.start], vertexOf[e.end], {}, e.props, e.tolerance});
        }
        return out;
    }

    Shape3d EdgesReplaced(const Shape3d &curve, const std::vector<uint32_t> &olds, const std::vector<const Shape3d *> &news) {
        Shape3d out;
        std::vector<std::optional<uint32_t>> vertexOf(curve.Vertices().size());
        const auto vertex = [&](uint32_t v) {
            if (!vertexOf[v]) {
                vertexOf[v] = out.AddVertex(curve.Vertices()[v].point);
                out.SetVertexProps(*vertexOf[v], curve.Vertices()[v].props);
                out.SetVertexTolerance(*vertexOf[v], curve.Vertices()[v].tolerance);
            }
            return *vertexOf[v];
        };
        for (uint32_t k = 0; k < (uint32_t)curve.Edges().size(); ++k) {
            const Edge3d &old = curve.Edges()[k];
            const auto at = std::find(olds.begin(), olds.end(), k);
            if (at == olds.end()) {
                out.Add(Edge3d{old.curve, vertex(old.start), vertex(old.end), {}, old.props, old.tolerance});
                continue;
            }
            const Shape3d &by = *news[(size_t)(at - olds.begin())];
            const Edge3d &e = by.Edges()[0];
            const auto end = [&](uint32_t was, uint32_t now) {
                const Vector3 &p = by.Vertices()[now].point;
                return p == curve.Vertices()[was].point ? vertex(was) : out.AddVertex(p);
            };
            out.Add(Edge3d{e.curve, end(old.start, e.start), end(old.end, e.end), {}, e.props, e.tolerance});
        }
        return out;
    }

}
