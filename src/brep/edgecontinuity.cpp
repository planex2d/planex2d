// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/edgecontinuity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <variant>
#include <vector>

#include "planex/brep/facecurvature.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/brep/tangentproof.hpp"

namespace planex2d {

    namespace {

        // the bound the blends keep to: a proof is sharp enough where it lies this close to the stations'
        constexpr double sharp = 1e-4;

        // the edge on a fillet's surface as the line where its ball touches a support
        bool IsContactLine(const Shape3d &s, uint32_t face, uint32_t edge) {
            const RollingBallMap *ball = std::get_if<RollingBallMap>(&s.Faces()[face].Map());
            if (!ball)
                return false;
            const double across = ball->surface->Across(), rounding = ssi::PointRounding(across);
            const auto isAt = [&](const Edge &e, double v) { return std::abs(StartOf(e).y - v) <= rounding && std::abs(EndOf(e).y - v) <= rounding; };
            for (const Edge &e : s.Faces()[face].Domain().Edges().Edges())
                if (const Properties &p = PropsOf(e); p && p->edge3d == edge)
                    return std::holds_alternative<Line>(e) && (isAt(e, 0.0) || isAt(e, across));
            return false;
        }

        class EdgeMeeting {
            private:
                const Shape3d &s;
                uint32_t edge;
                std::array<uint32_t, 2> faces;
                Curve<double, Vector3> c;
                std::array<LoftEnd, 2> sides;

                const SurfaceMap &MapOf(size_t k) const { return s.Faces()[faces[k]].Map(); }
                struct Station {
                    Vector3 p, across;
                    std::array<Vector3, 2> normals;
                };
                // the direction across the edge in the first face's tangent plane, and both normals turned to agree along the edge's
                // sides: the faces going on straight have equal ones
                Station At(double t) const {
                    Station x;
                    x.p = c.At(t);
                    const Vector3 along = Normalized(c.At(t, 1));
                    for (size_t k = 0; k < 2; ++k)
                        x.normals[k] = Normalized(Normal(MapOf(k), ToUV(MapOf(k), x.p))) * turned[k];
                    x.across = Normalized(Cross(x.normals[0], along));
                    return x;
                }
                std::array<double, 2> turned{1.0, 1.0};
                void Orient();
                void Prove(EdgeContinuity &out) const;

            public:
                EdgeMeeting(const Shape3d &s, uint32_t edge);
                EdgeContinuity Found() const;
        };

        EdgeMeeting::EdgeMeeting(const Shape3d &s, uint32_t edge) : s(s), edge(edge) {
            const Edge3d &e = s.Edges()[edge];
            if (e.faces.size() != 2)
                throw std::invalid_argument("the continuity along " + s.EdgeText(edge) + ": it borders " + std::to_string(e.faces.size()) + " faces, not two");
            faces = {e.faces[0], e.faces[1]};
            const std::optional<Curve<double, Vector3>> own = SpaceCurve(e, {s.Vertices()[e.start].point, s.Vertices()[e.end].point});
            if (!own)
                throw std::invalid_argument("the continuity along " + s.EdgeText(edge) + ": an edge on a fillet's surface is not measured yet");
            c = *own;
            for (size_t k = 0; k < 2; ++k) {
                sides[k].support = MapOf(k);
                sides[k].tolerance = s.Faces()[faces[k]].Tolerance();
                sides[k].face = s.FaceText(faces[k]);
                if (std::holds_alternative<RollingBallMap>(MapOf(k)) && !IsContactLine(s, faces[k], edge))
                    throw std::invalid_argument("the continuity along " + s.EdgeText(edge) + ": it is no line where the fillet " + s.FaceText(faces[k]) + " touches its faces");
            }
            Orient();
        }

        // each face's normal so that the face lies to the left of the edge on the first and to the right on the second
        void EdgeMeeting::Orient() {
            for (size_t k = 0; k < 2; ++k)
                for (const Wire &loop : s.Faces()[faces[k]].Domain().Loops())
                    for (const Edge &e : loop.Edges())
                        if (const Properties &q = PropsOf(e); q && q->edge3d == edge) {
                            // a face's domain lies to the left of its outline, seen against the map's normal
                            turned[k] = s.RunsAlong(faces[k], e) == (k == 0) ? 1.0 : -1.0;
        }
        }

        // the first face's direction across at the poles' places, halved until its own proof is small beside `sharp`; the second
        // face's proof against it gives the angle, both faces' curvature proofs the jump
        void EdgeMeeting::Prove(EdgeContinuity &out) const {
            Curve<double, Vector3> x = c;
            for (int round = 0; round <= 9; ++round) {
                std::vector<Vector3> d1, d2;
                for (size_t k = 0; k < x.poles.size(); ++k) {
                    double u = 0.0;
                    for (size_t i = k + 1; i <= k + x.degree; ++i)
                        u += x.knots[i] / (double)x.degree;
                    const Station at = At(u);
                    d1.push_back(at.across);
                    d2.push_back(at.normals[0] * NormalCurvatureAlong(MapOf(0), at.p, at.normals[0], at.across));
                }
                const std::optional<double> own = ProvenMiss(sides[0], x, d1), other = ProvenMiss(sides[1], x, d1);
                if (!own || !other)
                    return;
                const double angle = std::asin(std::min(1.0, *own)) + std::asin(std::min(1.0, *other));
                if (std::isfinite(*own + *other) && angle - out.angle.most <= sharp) {
                    out.angle.bound = angle;
                    if (!out.curvature)
                        return;
                    const std::optional<double> k0 = ProvenCurvature(sides[0], x, d1, d2), k1 = ProvenCurvature(sides[1], x, d1, d2);
                    if (!k0 || !k1)
                        return;
                    if (*k0 + *k1 - out.curvature->most <= sharp * std::max(1.0, out.curvature->most)) {
                        out.curvature->bound = *k0 + *k1;
                        return;
                    }
                }
                std::vector<double> middles;
                for (size_t i = x.degree; i < x.poles.size(); ++i)
                    if (x.knots[i + 1] > x.knots[i])
                        middles.push_back(0.5 * (x.knots[i] + x.knots[i + 1]));
                for (size_t i = 0; i < x.weights.size(); ++i)
                    x.poles[i] = x.poles[i] * x.weights[i];
                for (const double u : middles) {
                    if (!x.weights.empty()) {
                        std::vector<double> t = x.knots;
                        InsertKnot(t, x.weights, x.degree, u);
                    }
                    InsertKnot(x.knots, x.poles, x.degree, u);
                }
                for (size_t i = 0; i < x.weights.size(); ++i)
                    x.poles[i] = x.poles[i] * (1.0 / x.weights[i]);
            }
        }

        EdgeContinuity EdgeMeeting::Found() const {
            constexpr int stations = 64;
            EdgeContinuity out;
            EdgeContinuity::Miss jump;
            const auto grow = [](EdgeContinuity::Miss &m, double x, const Vector3 &p) {
                if (x > m.most) {
                    m.most = x;
                    m.where = p;
                }
            };
            out.gap.where = out.angle.where = jump.where = c.At(c.First());
            const bool isContact = IsContactLine(s, faces[0], edge) || IsContactLine(s, faces[1], edge);
            for (int k = 0; k <= stations; ++k) {
                const Station x = At(c.First() + (c.Last() - c.First()) * k / stations);
                if (!isContact) {
                    for (size_t f = 0; f < 2; ++f)
                        grow(out.gap, Norm(ToXYZ(MapOf(f), ToUV(MapOf(f), x.p)) - x.p), x.p);
                    grow(out.angle, std::atan2(Norm(Cross(x.normals[0], x.normals[1])), Dot(x.normals[0], x.normals[1])), x.p);
                }
                grow(jump, std::abs(NormalCurvatureAlong(MapOf(0), x.p, x.normals[0], x.across) - NormalCurvatureAlong(MapOf(1), x.p, x.normals[1], x.across)), x.p);
            }
            if (out.angle.most <= sharp)
                out.curvature = jump;
            if (isContact) {
                out.gap.bound = out.angle.bound = 0.0;
                return out;
            }
            // a crease has no proof: its sine says nothing of an angle past a right one
            if (out.angle.most < 0.25 * std::numbers::pi)
                Prove(out);
            return out;
        }

    }

    EdgeContinuity EdgeContinuity::Along(const Shape3d &s, uint32_t edge) { return EdgeMeeting(s, edge).Found(); }

}
