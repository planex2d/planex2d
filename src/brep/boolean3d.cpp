// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/boolean3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "planex/boolean/cut.hpp"
#include "planex/boolean/snap.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/sharedborder.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/config.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/parallel.hpp"
#include "planex/core/timer.hpp"
#include "planex/shape/identification.hpp"
#include "planex/shape/measure.hpp"
#include "planex/shape/relate.hpp"

namespace planex2d {

    namespace {

        // a piece's side of the other shape; on: in a face of the other on one surface with it, the outward normals the same
        // way or opposite
        enum class Side { Outside, Inside, Same, Opposite };

        using Pairs = std::vector<std::pair<uint32_t, uint32_t>>;

        // the affine map taking the three points p to q, none where p are on one line
        std::optional<Affine2> Through(const std::array<Vertex, 3> &p, const std::array<Vertex, 3> &q) {
            const Vertex a = p[1] - p[0], b = p[2] - p[0], c = q[1] - q[0], d = q[2] - q[0];
            const double det = Cross(a, b);
            if (!(std::abs(det) > 0.0))
                return std::nullopt;
            Affine2 g{{(c.x * b.y - d.x * a.y) / det, (d.x * a.x - c.x * b.x) / det, (c.y * b.y - d.y * a.y) / det, (d.y * a.x - c.y * b.x) / det}, {}};
            g.t = q[0] - Vertex{g.m[0] * p[0].x + g.m[1] * p[0].y, g.m[2] * p[0].x + g.m[3] * p[0].y};
            return g;
        }

        std::optional<Affine2> MotionOverWhole(const Face3d &from, const Face3d &to, double tolerance) {
            const auto through = Through;
            const std::optional<Vertex> o = from.Domain().Edges().InteriorPoint();
            if (!o)
                return std::nullopt;
            const BBox box = from.Domain().Box();
            // a thousandth of the face: far within half a turn, well above rounding
            const double h = 1e-3 * std::max(box.x1 - box.x0, box.y1 - box.y0);
            const auto near = [&](const Vertex &uv, const Vertex &at) { return NearestCopy(to.Map(), from.PointAt(uv), at); };
            const Vertex start = to.UVOf(from.PointAt(*o));
            const std::array<Vertex, 3> small{*o, *o + Vertex{h, 0.0}, *o + Vertex{0.0, h}};
            const std::optional<Affine2> rough = through(small, {start, near(small[1], start), near(small[2], start)});
            std::vector<Vertex> p;
            for (const Edge &e : from.Domain().Edges().Edges())
                if (const Properties &q = PropsOf(e); q && q->edge3d)
                    for (const double t : {0.0, 1.0 / 3.0, 2.0 / 3.0})
                        p.push_back(ExactPointAtFraction(e, t));
            if (!rough || p.size() < 3)
                return std::nullopt;
            size_t i = 1, j = 2;
            for (size_t k = 1; k < p.size(); ++k)
                if (Norm(p[k] - p[0]) > Norm(p[i] - p[0]))
                    i = k;
            for (size_t k = 1; k < p.size(); ++k)
                if (std::abs(Cross(p[i] - p[0], p[k] - p[0])) > std::abs(Cross(p[i] - p[0], p[j] - p[0])))
                    j = k;
            const auto image = [&](const Vertex &uv) { return near(uv, (*rough)(uv)); };
            const std::optional<Affine2> g = through({p[0], p[i], p[j]}, {image(p[0]), image(p[i]), image(p[j])});
            if (!g)
                return std::nullopt;
            for (const Vertex &q : p)
                if (Norm((*g)(q) - image(q)) > tolerance) {
                    return std::nullopt;
                }
            return g;
        }

        // the motion over the whole outline; onto a B-spline face (its surface ending at its border) where that finds none,
        // through the points of the outline and of a 5 by 5 grid over the face's box whose foot falls inside its parameter
        // range, checked on them (`IsOnOneSurface`'s rule)
        std::optional<Affine2> MotionBetween(const Face3d &from, const Face3d &to, double tolerance) {
            static Timer timing("planex brep boolean motion between");
            Region timed(timing);
            if (const std::optional<Affine2> whole = MotionOverWhole(from, to, tolerance))
                return whole;
            const BSplineMap *m = std::get_if<BSplineMap>(&to.Map());
            if (!m)
                return std::nullopt;
            const double U0 = m->uKnots[m->uDegree] * m->uScale, U1 = m->uKnots[m->UCount()] * m->uScale;
            const double V0 = m->vKnots[m->vDegree] * m->vScale, V1 = m->vKnots[m->VCount()] * m->vScale;
            const double inU = 1e-9 * (U1 - U0), inV = 1e-9 * (V1 - V0);
            std::vector<Vertex> p, q;
            const auto take = [&](const Vertex &uv) {
                const Vertex foot = m->ToUV(from.PointAt(uv));
                if (foot.x > U0 + inU && foot.x < U1 - inU && foot.y > V0 + inV && foot.y < V1 - inV) {
                    p.push_back(uv);
                    q.push_back(foot);
                }
            };
            for (const Edge &e : from.Domain().Edges().Edges())
                if (const Properties &props = PropsOf(e); props && props->edge3d)
                    for (const double t : {0.0, 1.0 / 3.0, 2.0 / 3.0})
                        take(ExactPointAtFraction(e, t));
            const BBox box = from.Domain().Box();
            for (int i = 0; i <= 4; ++i)
                for (int j = 0; j <= 4; ++j)
                    take({box.x0 + (box.x1 - box.x0) * i / 4.0, box.y0 + (box.y1 - box.y0) * j / 4.0});
            if (p.size() < 3)
                return std::nullopt;
            size_t i = 1, j = 2;
            for (size_t k = 1; k < p.size(); ++k)
                if (Norm(p[k] - p[0]) > Norm(p[i] - p[0]))
                    i = k;
            for (size_t k = 1; k < p.size(); ++k)
                if (std::abs(Cross(p[i] - p[0], p[k] - p[0])) > std::abs(Cross(p[i] - p[0], p[j] - p[0])))
                    j = k;
            const std::optional<Affine2> g = Through({p[0], p[i], p[j]}, {q[0], q[i], q[j]});
            if (!g)
                return std::nullopt;
            for (size_t k = 0; k < p.size(); ++k)
                if (Norm((*g)(p[k]) - q[k]) > tolerance)
                    return std::nullopt;
            return g;
        }

        // the turn about the origin that takes a's direction to b's
        Affine2 TurnOnto(const Vertex &a, const Vertex &b) {
            const double scale = 1.0 / (Norm(a) * Norm(b));
            const double cosine = Dot(a, b) * scale, sine = Cross(a, b) * scale;
            return Affine2{{cosine, -sine, sine, cosine}, {}};
        }

        // two maps of one cone differ by a turn about the tip, the pictures' origin: the turn that puts a point of from
        // where to's map reads it. A cone's turns lie over each other in the plane, so its faces are placed through a
        // point of space, not by their pictures
        std::optional<Affine2> TurnBetween(const Face3d &from, const Face3d &to) {
            const std::optional<Vertex> inner = from.Domain().Edges().InteriorPoint();
            if (!inner)
                return std::nullopt;
            return TurnOnto(*inner, ToUV(to.Map(), from.PointAt(*inner)));
        }

        // an edge moved by a rigid motion: mirrored first where it turns the plane over, then turned and shifted
        Edge Moved(Edge e, const Affine2 &g) {
            std::visit([&](auto &x) {
                if (g.Det() < 0.0)
                    x.Mirror(Vertex{0.0, 0.0}, Vertex{1.0, 0.0});
                x.Rotate(Vertex{0.0, 0.0}, g.m[0], g.m[2]);
                x.Translate(g.t);
            }, e);
            return e;
        }

        // a picture on one cone face, in another's picture: cut where it crosses the other map's seam (the ray through a
        // point of that seam, as its own map reads it), each piece turned about the tip to where the other map reads its
        // middle. One motion for the whole face would put what lies beyond that seam on the wrong turn
        std::vector<Edge> CarriedAcross(const Edge &picture, const Face3d &from, const Face3d &to) {
            const double tol = Tol(LengthScaleOf(picture));
            const Vertex along = Normalized(ToUV(from.Map(), std::get<ConeMap>(to.Map()).OnSeam()));
            double reach = 0.0;
            for (const Vertex &p : {StartOf(picture), MidPointOf(picture), EndOf(picture)})
                reach = std::max(reach, Norm(p));
            const Line ray(Vertex{}, along * (2.0 * reach));
            std::vector<Vertex> cuts;
            std::visit([&](const auto &c) {
                ForEachPart(c, [&](const auto &part) {
                    for (const Vertex &x : CommonPoints(ray, part, tol))
                        if (!x.IsClose(StartOf(picture), tol) && !x.IsClose(EndOf(picture), tol))
                            cuts.push_back(x);
                });
            }, picture);
            std::vector<Edge> out;
            for (const Edge &piece : Pieces(picture, cuts)) {
                const Vertex middle = MidPointOf(piece);
                out.push_back(Moved(piece, TurnOnto(middle, ToUV(to.Map(), from.PointAt(middle)))));
            }
            return out;
        }

        void RefuseUnchecked(const Shape3d &s, const std::string &call) {
            if (!config::state->check_on_3d_booleans)
                return;
            if (const std::vector<std::string> problems = s.Check(); !problems.empty())
                throw std::invalid_argument(call + ": the result does not pass its check (" + problems.front() + (problems.size() > 1 ? ", and " + std::to_string(problems.size() - 1) + " more)" : ")"));
        }

        // not on a cone: its (u, v) is the cone unrolled, where a sector of more than 180 degrees lies over its own copy
        // one turn on
        void RefuseDoubleCover(const Shape3d &s, const std::string &call) {
            static Timer timing("planex brep boolean double cover check");
            Region timed(timing);
            for (const Face3d &f : s.Faces()) {
                if (std::holds_alternative<ConeMap>(f.Map()))
                    continue;
                for (const Affine2 &turn : Seams(f.Map())) {
                    Wire turned;
                    for (const Edge &e : f.Domain().Edges().Edges())
                        turned.Add(Moved(e, turn));
                    if (!Relate(RelateOperand{2, f.Domain().Edges(), {}}, RelateOperand{2, turned, {}}).Matches("F********"))
                        throw std::invalid_argument(call + ": a face covers part of its surface twice, at " +
                                                    PointText(f.PointAt(StartOf(f.Domain().Edges().Edges().front()))));
                }
            }
        }

        // with a solid among the operands every shell of the result is closed, no edge in an odd number of its faces: an
        // open one is a fault of a step before. An even number above two is left: a glue may make it
        void RefuseOpenShell(const Shape3d &s, const std::string &call) {
            for (const Shell3d &shell : s.Shells())
                for (const auto &[e, uses] : s.EdgeUses(shell))
                    if (uses.size() % 2 == 1)
                        throw std::invalid_argument(call + ": the result's shell is not closed, at " + PointText(s.Vertices()[s.Edges()[e].start].point));
        }

        Edge AsCut(Edge e, uint32_t cut) {
            SetProps(e, ChangedProperties(PropsOf(e), [&](ShapeProperties &q) {
                q.edge3d.reset();
                q.cut = cut;
            }));
            return e;
        }

        // near: the (u, v) its picture starts from; isReversed: the guide and ends reversed, the picture to be turned back
        struct LyingPiece {
            Edge guide;
            Vector3 start, end;
            Vertex near;
            bool isReversed = false;
        };

        // a circle or arc in a plane, lying on a sphere's face, in pieces: split at a pole it passes (every u there is the
        // point) and where it crosses the face's seam (the half-plane of the axis at the domain's first u), each split's
        // point by its closed form: the pole, the seam's own point of that latitude. The seam plane meets the circle in
        // two points (its two roots symmetric about the phase): a pole on it is one of them. A piece from a pole starts
        // at the pole's u of the piece: the longitude of its tangent there (one at a pole only at its end is reversed).
        // Any other edge whole
        std::vector<LyingPiece> LyingPieces(const Face3d &onto, const SurfaceMap &guideMap, const Edge &guide, const Vector3 &start, const Vector3 &end) {
            const auto nearOf = [&](const Edge &g) { return onto.UVOf(ToXYZ(guideMap, ExactPointAtFraction(g, 0.125))); };
            const SphereMap *sphere = std::get_if<SphereMap>(&onto.Map());
            const PlaneMap *plane = std::get_if<PlaneMap>(&guideMap);
            const Circle *circle = std::get_if<Circle>(&guide);
            const Arc *arc = std::get_if<Arc>(&guide);
            if (!sphere || !plane || (!circle && !arc))
                return {{guide, start, end, nearOf(guide)}};
            const double turn = 2.0 * std::numbers::pi;
            const double sweep = circle ? turn : arc->Sweep();
            const Vertex centre = circle ? circle->Center() : arc->Center(), from = circle ? circle->Start() : arc->Start(), to = circle ? from : arc->End();
            const bool ccw = circle ? circle->CCW() : arc->CCW();
            const Vertex w0 = from - centre, w1 = ccw ? Vertex{-w0.y, w0.x} : Vertex{w0.y, -w0.x};
            const auto at = [&](double t) { return circle ? circle->PointAt(t) : arc->PointAt(t); };
            const auto angleOf = [&](const Vertex &p) { return circle ? circle->Param(p) : arc->Param(p); };
            const AxisSystem &f = plane->frame;
            const auto lifted = [&](const Vertex &w) { return f.XDirection() * w.x + f.YDirection() * w.y; };
            const Vector3 o = sphere->frame.Origin(), n = sphere->frame.Normal();
            const double scale = Norm(o) + sphere->radius;
            const auto isInside = [&](double t) {
                const Vertex p = at(t);
                return t > 0.0 && t < sweep && Norm(p - from) > Tol(scale) && Norm(p - to) > Tol(scale);
            };
            struct Split {
                double t;
                Vector3 p;
                bool isPole;
            };
            std::vector<Split> splits{{0.0, start, false}, {sweep, end, false}};
            std::vector<double> poles;
            for (const double side : {-1.0, 1.0})
                if (const Vector3 pole = o + n * (side * sphere->radius); f.IsOn(pole)) {
                    poles.push_back(angleOf(f.ToHV(pole)));
                    if (isInside(poles.back()))
                        splits.push_back({poles.back(), pole, true});
                    splits[0].isPole = splits[0].isPole || Norm(at(poles.back()) - from) <= Tol(scale);
                    splits[1].isPole = splits[1].isPole || Norm(at(poles.back()) - to) <= Tol(scale);
                }
            const BBox box = onto.Domain().Box();
            if (box.x1 - box.x0 >= turn * sphere->radius - Tol(turn * sphere->radius) && poles.size() < 2) {
                const Vector3 d = sphere->frame.InPlaneDirection(box.x0 / sphere->radius), m = Cross(n, d);
                const double a = Dot(f.ToXYZ(centre) - o, m), b = Dot(lifted(w0), m), c = Dot(lifted(w1), m);
                const double phase = std::atan2(c, b), size = std::hypot(b, c);
                std::vector<double> roots;
                if (poles.size() == 1)
                    roots = {2.0 * phase - poles[0]};
                else if (size > 0.0 && std::abs(a) <= size)
                    roots = {phase - std::acos(-a / size), phase + std::acos(-a / size)};
                for (double t : roots) {
                    t -= turn * std::floor(t / turn);
                    const Vector3 p = f.ToXYZ(at(t));
                    if (isInside(t) && Dot(p - o, d) > 0.0 && (poles.empty() || Norm(at(t) - at(poles[0])) > Tol(scale)))
                        splits.push_back({t, sphere->ToXYZ({box.x0, sphere->ToUV(p).y}), false});
                }
            }
            if (splits.size() == 2 && !splits[0].isPole && !splits[1].isPole)
                return {{guide, start, end, nearOf(guide)}};
            std::sort(splits.begin(), splits.end(), [](const Split &p, const Split &q) { return p.t < q.t; });
            const auto poleUV = [&](const Split &s, double outward, const Edge &piece) {
                const Vector3 tangent = lifted(w1 * std::cos(s.t) - w0 * std::sin(s.t)) * outward;
                const Vertex uv{sphere->radius * PositiveAngleOf({Dot(tangent, sphere->frame.XDirection()), Dot(tangent, sphere->frame.YDirection())}),
                                sphere->ToUV(s.p).y};
                return NearestCopy(onto.Map(), uv, nearOf(piece));
            };
            std::vector<LyingPiece> out;
            for (size_t k = 0; k + 1 < splits.size(); ++k) {
                const Split &s0 = splits[k], &s1 = splits[k + 1];
                const Edge piece = circle && splits.size() == 2 ? guide : Edge(Arc(at(s0.t), k + 2 == splits.size() ? to : at(s1.t), centre, ccw));
                if (s0.isPole || !s1.isPole)
                    out.push_back({piece, s0.p, s1.p, s0.isPole ? poleUV(s0, 1.0, piece) : nearOf(piece)});
                else {
                    const Edge back = ReversedOf(piece);
                    out.push_back({back, s1.p, s0.p, poleUV(s1, -1.0, back), true});
                }
            }
            return out;
        }

        // the faces of a and b on one surface, their boxes overlapping
        Pairs OnOneSurface(const Shape3d &a, const Shape3d &b) {
            static Timer timing("planex brep boolean one surface pairs");
            Region timed(timing);
            Pairs out;
            std::vector<BBox3> boxes;
            for (const Face3d &g : b.Faces())
                boxes.push_back(g.Box());
            for (uint32_t f = 0; f < (uint32_t)a.Faces().size(); ++f) {
                const BBox3 box = a.Faces()[f].Box();
                for (uint32_t g = 0; g < (uint32_t)b.Faces().size(); ++g)
                    if (box.Overlaps(boxes[g], ssi::fitTolerance) && ssi::IsOnOneSurface(a.Faces()[f], b.Faces()[g]))
                        out.emplace_back(f, g);
            }
            return out;
        }

        bool IsWithinRounding(const Face3d &f, const SurfaceMap &map) {
            const BBox box = f.Domain().Box();
            for (int i = 0; i <= 4; ++i)
                for (int j = 0; j <= 4; ++j) {
                    const Vector3 p = f.PointAt({box.x0 + (box.x1 - box.x0) * i / 4.0, box.y0 + (box.y1 - box.y0) * j / 4.0});
                    if (Norm(p - ToXYZ(map, ToUV(map, p))) > Tol(Norm(p)))
                        return false;
                }
            return true;
        }

        // per face: its outward normal, out of the material, is minus its map's
        std::vector<bool> ReversedFaces(const Shape3d &s) {
            std::vector<bool> isVoid(s.Shells().size(), false);
            for (const Solid3d &solid : s.Solids())
                for (const OrientedShell &l : solid.shells)
                    isVoid[l.shell] = l.isReversed;
            std::vector<bool> out(s.Faces().size(), false);
            for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h)
                for (const OrientedFace &o : s.Shells()[h].faces)
                    out[o.face] = o.isReversed != isVoid[h];
            return out;
        }

        // both shapes imprinted with their cut, and faces on one surface each with the other's outline (carried by the
        // motion between their pictures): the cut edges each received. withContacts (Glue's): the contact
        // curves too, and the touches inside faces as inner vertices; sourcesA: per face of sa, handed on to its pieces
        std::array<std::vector<uint32_t>, 2> Imprinted(Shape3d &sa, Shape3d &sb, const std::string &call, bool withContacts = false,
                                                       FaceSources *sourcesA = nullptr) {
            static Timer timing("planex brep boolean imprint");
            Region timed(timing);
            sa.ForgetCuts();
            sb.ForgetCuts();
            const ssi::CutEdges cuts = ssi::Intersection(sa, sb, withContacts);
            if (cuts.refused)
                throw std::invalid_argument(call + ": " + *cuts.refused);
            std::array<std::vector<FaceCurve>, 2> curves;
            if (!cuts.edges.empty() || !cuts.contacts.empty()) {
                const std::optional<std::array<std::vector<FaceCurve>, 2>> traced = ssi::FaceCurvesOf(sa, sb, cuts);
                if (!traced)
                    throw std::invalid_argument(call + ": a cut's picture not within the fit tolerance");
                curves = *traced;
            }
            // a sheet's cut ends where its border pierces the other shape's face: there the cut on that face has a loose end
            // and separates nothing, so it stays inside the face as a contact does
            if (sa.Solids().empty())
                for (FaceCurve &c : curves[1])
                    if (c.kind == FaceCurve::Kind::Cut)
                        c.kind = FaceCurve::Kind::Contact;
            uint32_t next = (uint32_t)(cuts.edges.size() + cuts.contacts.size());
            for (const auto &[fa, fb] : cuts.onOneSurface) {
                static Timer timing("planex brep boolean outlines");
                Region timed(timing);
                const Face3d &from = sb.Faces()[fb], &to = sa.Faces()[fa];
                // a cone's outlines edge by edge, each 3D edge once
                if (std::holds_alternative<ConeMap>(to.Map())) {
                    std::set<uint32_t> carried;
                    for (const Edge &e : from.Domain().Edges().Edges())
                        if (const Properties &q = PropsOf(e); q && q->edge3d && carried.insert(*q->edge3d).second)
                            for (const Edge &piece : CarriedAcross(e, from, to))
                                curves[0].push_back({fa, AsCut(piece, next++), FaceCurve::Kind::Outline});
                    carried.clear();
                    for (const Edge &e : to.Domain().Edges().Edges())
                        if (const Properties &q = PropsOf(e); q && q->edge3d && carried.insert(*q->edge3d).second)
                            for (const Edge &piece : CarriedAcross(e, to, from))
                                curves[1].push_back({fb, AsCut(piece, next++), FaceCurve::Kind::Outline});
                    continue;
                }
                const std::optional<Affine2> g = MotionBetween(from, to, ssi::fitTolerance);
                if (!g)
                    throw std::invalid_argument(call + ": two faces on one surface whose pictures differ by more than a motion");
                for (const Edge &e : sb.Faces()[fb].Domain().Edges().Edges())
                    if (const Properties &q = PropsOf(e); q && q->edge3d)
                        curves[0].push_back({fa, AsCut(Moved(e, *g), next++), FaceCurve::Kind::Outline});
                const Affine2 back = g->Inverse();
                for (const Edge &e : sa.Faces()[fa].Domain().Edges().Edges())
                    if (const Properties &q = PropsOf(e); q && q->edge3d)
                        curves[1].push_back({fb, AsCut(Moved(e, back), next++), FaceCurve::Kind::Outline});
            }
            // an edge lying in a face of the other shape is the cut there (its own face flush with that face: its outline
            // above); drawn as the cut of that face's surface with the one of its own two faces that crosses it most. Where
            // none crosses it (each tangent to it along the edge, unit normals parallel within a thousandfold rounding: a
            // cylinder's seam on the plane it lies on) the edge is a contact line, not a cut; so is
            // one whose own faces all go to one side of the surface (their directions into themselves, left of their
            // pictures as the loops run, against its normal), left out of the Booleans and kept by Glue as a contact. Not a
            // solid's reflex edge (each face leaves it out of the other's material): the surface runs through the material on
            // both sides of it, a cut that parts the material on the faces' side in two
            std::array<std::vector<uint32_t>, 2> lying;
            std::vector<Vector3> shared = cuts.points;
            const std::array<std::vector<bool>, 2> isOut = cuts.lying.empty() ? std::array<std::vector<bool>, 2>{} : std::array{ReversedFaces(sa), ReversedFaces(sb)};
            for (const ssi::LyingEdge &l : cuts.lying) {
                static Timer timing("planex brep boolean lying edges");
                Region timed(timing);
                const Shape3d &own = l.isOfA ? sa : sb, &other = l.isOfA ? sb : sa;
                const Edge3d &e = own.Edges()[l.edge];
                const Face3d &onto = other.Faces()[l.face];
                const auto isFlush = [&](uint32_t f) {
                    return std::count(cuts.onOneSurface.begin(), cuts.onOneSurface.end(), l.isOfA ? std::pair{f, l.face} : std::pair{l.face, f}) > 0;
                };
                if (std::any_of(e.faces.begin(), e.faces.end(), isFlush))
                    continue;
                const std::optional<std::pair<SurfaceMap, Edge>> guide = std::visit([](const auto &c) -> std::optional<std::pair<SurfaceMap, Edge>> {
                    if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                        return std::nullopt;
                    else
                        return std::pair{c.map, Edge(c.curve)};
                }, StretchOf(e.curve, l.from, l.to, call));
                if (!guide)
                    throw std::invalid_argument(call + ": an edge lying on a face has no picture to draw it from, at " + PointText(own.Vertices()[e.start].point));
                const auto pointAt = [&](double t) { return ToXYZ(guide->first, ExactPointAtFraction(guide->second, t)); };
                const Vector3 middle = pointAt(0.5), n = onto.NormalAt(onto.UVOf(middle));
                const auto crossing = [&](uint32_t f) { return Norm(Cross(own.Faces()[f].NormalAt(own.Faces()[f].UVOf(middle)), n)); };
                const uint32_t across = *std::max_element(e.faces.begin(), e.faces.end(), [&](uint32_t f, uint32_t g) { return crossing(f) < crossing(g); });
                if (Norm(Cross(Normalized(own.Faces()[across].NormalAt(own.Faces()[across].UVOf(middle))), Normalized(n))) <= ssi::PointRounding(0.0))
                    continue;
                std::array<int, 3> sides{};
                // per use its direction into the face and the normal out of the material
                std::vector<std::array<Vector3, 2>> uses;
                for (const uint32_t f : e.faces) {
                    const Wire &domain = own.Faces()[f].Domain().Edges();
                    const std::vector<char> isAgainst = domain.FaceOrientation();
                    for (size_t k = 0; k < domain.Edges().size(); ++k)
                        if (const Properties &q = PropsOf(domain.Edges()[k]); q && q->edge3d == l.edge) {
                            const double half = 0.5 * (l.from + l.to), at = own.RunsAlong(f, domain.Edges()[k]) ? half : 1.0 - half;
                            const Vertex uv = PointAtFraction(domain.Edges()[k], at), t = TangentAtFraction(domain.Edges()[k], at) * (isAgainst[k] ? -1.0 : 1.0);
                            const SurfacePartials d = Partials(own.Faces()[f].Map(), uv);
                            const bool isTangent = Norm(Cross(Normalized(own.Faces()[f].NormalAt(uv)), Normalized(n))) <= ssi::PointRounding(0.0);
                            ++sides[isTangent ? 2 : Dot(d.u * -t.y + d.v * t.x, n) < 0.0 ? 0 : 1];
                            uses.push_back({Normalized(d.u * -t.y + d.v * t.x), Normalized(own.Faces()[f].NormalAt(uv)) * (isOut[l.isOfA ? 0 : 1][f] ? -1.0 : 1.0)});
                        }
                }
                const bool isReflex = !own.Solids().empty() && uses.size() == 2 && Dot(uses[0][0], uses[1][1]) > ssi::PointRounding(0.0) &&
                                      Dot(uses[1][0], uses[0][1]) > ssi::PointRounding(0.0);
                const bool isContact = sides[2] == 0 && (sides[0] == 0) != (sides[1] == 0) && !isReflex;
                if (isContact && !withContacts)
                    continue;
                const Vector3 start = l.from > 0.0 ? pointAt(0.0) : own.Vertices()[e.start].point, end = l.to < 1.0 ? pointAt(1.0) : own.Vertices()[e.end].point;
                // the fit of the cuts' own pictures
                const std::vector<LyingPiece> pieces = LyingPieces(onto, guide->first, guide->second, start, end);
                for (const LyingPiece &piece : pieces) {
                    const std::optional<Edge> picture = ssi::CutPicture(onto.Map(), own.Faces()[across].Map(), onto.Map(), guide->first, piece.guide, piece.start, piece.end,
                                                                        piece.near, ssi::fitTolerance);
                    if (!picture)
                        throw std::invalid_argument(call + ": an edge lying on a face could not be drawn on it, at " + PointText(middle));
                    curves[l.isOfA ? 1 : 0].push_back({l.face, AsCut(piece.isReversed ? ReversedOf(*picture) : *picture, next++), isContact ? FaceCurve::Kind::Contact : FaceCurve::Kind::Outline});
                    if (&piece != &pieces.back())
                        shared.push_back(piece.isReversed ? piece.start : piece.end);
                }
                lying[l.isOfA ? 0 : 1].push_back(l.edge);
            }
            std::array<std::vector<std::pair<uint32_t, Vector3>>, 2> through, touches;
            for (const ssi::EdgeAtFork &x : cuts.atForks)
                through[x.isOfA ? 0 : 1].emplace_back(x.edge, cuts.points[x.fork]);
            for (const ssi::FaceTouch &t : cuts.touches)
                touches[t.isOfA ? 0 : 1].emplace_back(t.face, t.point);
            // the two shapes imprinted on threads (each writes its own shape, reads the cut)
            std::array<std::vector<uint32_t>, 2> made;
            ForEachOnThreads(2, [&](size_t k) {
                if (k == 0 && (!curves[0].empty() || !lying[0].empty() || !touches[0].empty()))
                    made[0] = sa.Imprint(curves[0], shared, lying[0], through[0], sourcesA, touches[0]);
                if (k == 1 && (!curves[1].empty() || !lying[1].empty() || !touches[1].empty()))
                    made[1] = sb.Imprint(curves[1], shared, lying[1], through[1], nullptr, touches[1]);
            });
            return made;
        }

        // per solid, per face of it: its flag facing out of that solid's material
        std::vector<std::map<uint32_t, bool>> MaterialFlags(const Shape3d &s) {
            std::vector<std::map<uint32_t, bool>> out(std::max<size_t>(1, s.Solids().size()));
            for (uint32_t k = 0; k < (uint32_t)s.Solids().size(); ++k)
                for (const OrientedShell &l : s.Solids()[k].shells)
                    for (const OrientedFace &o : s.Shells()[l.shell].faces)
                        out[k][o.face] = o.isReversed != l.isReversed;
            return out;
        }

        // the solid of a whose material holds a face of out inside a that meets none of a's faces: a's solids each alone
        size_t SolidHolding(const Shape3d &a, const Shape3d &out, uint32_t face) {
            const Face3d &f = out.Faces()[face];
            const Vector3 p = f.PointAt(*f.Domain().Edges().InteriorPoint());
            for (uint32_t k = 0; k < (uint32_t)a.Solids().size(); ++k)
                if (SolidsOf(a, {k}, "Glue").Locate(p) == Where::Inside)
                    return k;
            throw std::invalid_argument("Glue: a face inside a solid lies in none of them, at " + PointText(p));
        }

        // the group of a's solid that a face of b inside a bounds: of a face of a in one group it meets at an edge, else of a
        // face of b inside a it meets, else the solid holding it
        size_t InsideGroup(const Shape3d &a, const Shape3d &out, std::vector<std::vector<size_t>> &groupsOf, const std::vector<uint32_t> &inside,
                           uint32_t face) {
            for (bool isGrowing = groupsOf[face].empty(); isGrowing;) {
                isGrowing = false;
                for (const uint32_t f : inside) {
                    if (!groupsOf[f].empty())
                        continue;
                    for (const uint32_t e : out.Faces()[f].Edges3d())
                        for (const uint32_t g : out.Edges()[e].faces)
                            if (groupsOf[f].empty() && groupsOf[g].size() == 1) {
                                groupsOf[f].push_back(groupsOf[g][0]);
                                isGrowing = true;
                            }
                }
            }
            if (groupsOf[face].empty())
                groupsOf[face].push_back(SolidHolding(a, out, face));
            return groupsOf[face][0];
        }

        // each piece's side of the other shape; a face on one surface with one of the other's is a piece of its own, on
        // where the other face holds its point (the band: faces on one surface are one face), the outward normals telling
        // same or opposite; else, and only then, the ray cast's inside or outside. Not told: refused
        std::vector<std::pair<Shell3d, Side>> SidedPieces(const Shape3d &s, const std::vector<uint32_t> &cuts, const Shape3d &other, const Pairs &pairs,
                                                          const std::string &call) {
            static Timer timing("planex brep boolean sides");
            Region timed(timing);
            std::map<uint32_t, std::vector<uint32_t>> partners;
            for (const auto &[f, g] : pairs)
                partners[f].push_back(g);
            std::vector<uint32_t> apart = cuts;
            for (const auto &[f, gs] : partners)
                for (uint32_t e : s.Faces()[f].Edges3d())
                    apart.push_back(e);
            const std::vector<bool> isReversed = ReversedFaces(s), isOtherReversed = ReversedFaces(other);
            std::vector<std::pair<Shell3d, Side>> out;
            for (const Shell3d &shell : s.Shells()) {
                const std::vector<Shell3d> pieces = s.Pieces(shell, apart);
                std::vector<std::optional<Side>> sideOf(pieces.size());
                std::vector<Shell3d> unsettled;
                for (size_t k = 0; k < pieces.size(); ++k) {
                    std::optional<Side> &side = sideOf[k];
                    const OrientedFace &o = pieces[k].faces.front();
                    if (const auto it = partners.find(o.face); it != partners.end() && pieces[k].faces.size() == 1)
                        if (const std::optional<Vertex> uv = s.Faces()[o.face].Domain().Edges().InteriorPoint()) {
                            const Vector3 p = s.Faces()[o.face].PointAt(*uv);
                            for (uint32_t g : it->second)
                                if (other.Faces()[g].Distance(p) <= ssi::fitTolerance) {
                                    const Vector3 n = s.Faces()[o.face].NormalAt(*uv) * (isReversed[o.face] ? -1.0 : 1.0);
                                    const Face3d &h = other.Faces()[g];
                                    const Vector3 m = h.NormalAt(h.UVOf(p)) * (isOtherReversed[g] ? -1.0 : 1.0);
                                    side = Dot(n, m) > 0.0 ? Side::Same : Side::Opposite;
                                }
                        }
                    if (!side)
                        unsettled.push_back(pieces[k]);
                }
                const std::vector<std::optional<Where>> sides = s.Sides(unsettled, other);
                for (size_t k = 0, j = 0; k < pieces.size(); ++k) {
                    if (!sideOf[k]) {
                        if (sides[j] && *sides[j] != Where::Boundary)
                            sideOf[k] = *sides[j] == Where::Inside ? Side::Inside : Side::Outside;
                        ++j;
                    }
                    if (!sideOf[k])
                        throw std::invalid_argument(call + ": a piece of a face could not be told inside, outside or on the other shape");
                    out.emplace_back(pieces[k], *sideOf[k]);
                }
            }
            return out;
        }

        std::vector<bool> Dropped(const Shape3d &s, const std::vector<std::pair<Shell3d, Side>> &pieces, const std::set<Side> &keep) {
            std::vector<bool> isDropped(s.Faces().size(), false);
            for (const auto &[piece, side] : pieces)
                if (!keep.count(side))
                    for (const OrientedFace &o : piece.faces)
                        isDropped[o.face] = true;
            return isDropped;
        }

        std::vector<bool> FacesOn(const Shape3d &s, const std::vector<std::pair<Shell3d, Side>> &pieces, Side side) {
            std::vector<bool> out(s.Faces().size(), false);
            for (const auto &[piece, at] : pieces)
                if (at == side)
                    for (const OrientedFace &o : piece.faces)
                        out[o.face] = true;
            return out;
        }

        Pairs Swapped(const Pairs &pairs) {
            Pairs out;
            for (const auto &[f, g] : pairs)
                out.emplace_back(g, f);
            return out;
        }

        Edge Linked(Edge e, uint32_t link) {
            SetProps(e, ChangedProperties(PropsOf(e), [&](ShapeProperties &q) { q.edge3d = link; }));
            return e;
        }

        const Edge &PictureOfEdge(const Face3d &f, uint32_t edge) {
            const std::vector<Edge> &all = f.Domain().Edges().Edges();
            return *std::find_if(all.begin(), all.end(), [&](const Edge &e) {
                const Properties &q = PropsOf(e);
                return q && q->edge3d == edge;
            });
        }

        bool IsOneParametrization(const Face3d &f, const Face3d &g, uint32_t edge) {
            const Edge &b = PictureOfEdge(g, edge);
            std::vector<Vertex> at{StartOf(b), EndOf(b), MidPointOf(b)};
            // a straight edge is read alike by a map and its mirror image across the edge's line: a point off it tells
            if (const std::optional<Vertex> inner = g.Domain().Edges().InteriorPoint())
                at.push_back(*inner);
            for (const Vertex &uv : at)
                if (const Vector3 p = g.PointAt(uv); Norm(f.PointAt(uv) - p) > Tol(Norm(p)))
                    return false;
            return true;
        }

        bool IsAcrossSeam(const Face3d &f, const Face3d &g, uint32_t edge) {
            if (!IsOneParametrization(f, g, edge))
                return false;
            const Edge &a = PictureOfEdge(f, edge), &b = PictureOfEdge(g, edge);
            const double tol = Tol(NormInf(StartOf(a)) + NormInf(EndOf(a)));
            const bool isSame = (StartOf(a).IsClose(StartOf(b), tol) && EndOf(a).IsClose(EndOf(b), tol)) ||
                                (StartOf(a).IsClose(EndOf(b), tol) && EndOf(a).IsClose(StartOf(b), tol));
            return !isSame;
        }

        bool LandsOn(const Affine2 &g, const Edge &a, const Edge &b) {
            const double tol = Tol(NormInf(StartOf(b)) + NormInf(EndOf(b)));
            const Vertex p = g(StartOf(a)), q = g(EndOf(a));
            return (p.IsClose(StartOf(b), tol) && q.IsClose(EndOf(b), tol)) || (p.IsClose(EndOf(b), tol) && q.IsClose(StartOf(b), tol));
        }

        std::optional<Affine2> SeamMotion(const Face3d &from, const Face3d &to, uint32_t edge) {
            const Edge &a = PictureOfEdge(from, edge), &b = PictureOfEdge(to, edge);
            for (const Affine2 &seam : Seams(to.Map()))
                for (const Affine2 &g : {seam, seam.Inverse()})
                    if (LandsOn(g, a, b))
                        return g;
            return std::nullopt;
        }

        // two pieces of one parametrization need no motion where they read their edge alike (a motion found by nearness would
        // jump a turn on a large piece), the seam's own where they hold two copies of it
        std::optional<Affine2> JoinMotion(const Face3d &from, const Face3d &to, uint32_t edge) {
            if (!IsOneParametrization(to, from, edge))
                return MotionBetween(from, to, ssi::fitTolerance);
            if (IsAcrossSeam(to, from, edge))
                return SeamMotion(from, to, edge);
            return Affine2{};
        }

        // a seam a face holds: an edge's two pictures in the face, the second the first moved by turn
        struct HeldSeam {
            Edge first, second;
            Affine2 turn;

            // the whole turns that bring p next to the middle between the two pictures: into the window they bound
            Affine2 TurnInto(Vertex p) const {
                const Vertex middle = (MidPointOf(first) + MidPointOf(second)) * 0.5;
                Affine2 out;
                for (const Affine2 &g : {turn, turn.Inverse()})
                    while (Norm(g(p) - middle) < Norm(p - middle)) {
                        p = g(p);
                        out = g * out;
                    }
                return out;
            }
        };

        // one for each seam of its surface that the face holds
        std::vector<HeldSeam> HeldSeams(const Face3d &f) {
            std::vector<HeldSeam> out;
            const std::vector<Edge> &pictures = f.Domain().Edges().Edges();
            const auto link = [](const Edge &e) -> std::optional<uint32_t> {
                const Properties &q = PropsOf(e);
                return q ? q->edge3d : std::nullopt;
            };
            for (const Affine2 &seam : Seams(f.Map())) {
                const size_t before = out.size();
                for (const Edge &a : pictures)
                    for (const Edge &b : pictures)
                        if (out.size() == before && &a != &b && link(a) && link(a) == link(b) && LandsOn(seam, a, b))
                            out.push_back({a, b, seam});
            }
            return out;
        }

        // the line through a seam's picture in a face's own (u, v), cut to the face's box; none where the face's outline
        // stays on one side of it. Within the fit of two faces' pictures the outline lies on the line
        std::optional<Edge> CarrierAcross(const Face3d &f, const Affine2 &toFace, const Edge &seam) {
            const Vertex o = toFace(StartOf(seam)), d = Normalized(toFace(EndOf(seam)) - o);
            bool isLeft = false, isRight = false;
            for (const Edge &e : f.Domain().Edges().Edges())
                for (const Vertex &p : {StartOf(e), MidPointOf(e)}) {
                    const double off = Cross(d, p - o);
                    isLeft = isLeft || off > ssi::fitTolerance;
                    isRight = isRight || off < -ssi::fitTolerance;
                }
            if (!isLeft || !isRight)
                return std::nullopt;
            const BBox box = f.Domain().Box();
            double from = std::numeric_limits<double>::infinity(), to = -from;
            for (const Vertex &corner : {Vertex{box.x0, box.y0}, Vertex{box.x1, box.y0}, Vertex{box.x0, box.y1}, Vertex{box.x1, box.y1}}) {
                from = std::min(from, Dot(d, corner - o));
                to = std::max(to, Dot(d, corner - o));
            }
            return Line(o + d * from, o + d * to);
        }

        // a cone's seam, given by a point of it, in another face's own picture: the ray from the tip between the face's
        // nearest and farthest outline points, where the face's map reads it; none where it does not run through the
        // face. Its copies a turn on are not tried: in the plane they lie over a wide cone's own picture
        std::optional<Edge> RayAcross(const Face3d &f, const Vector3 &onSeam) {
            double near = std::numeric_limits<double>::infinity(), far = 0.0;
            for (const Edge &e : f.Domain().Edges().Edges())
                for (const Vertex &p : {StartOf(e), MidPointOf(e), EndOf(e)}) {
                    near = std::min(near, Norm(p));
                    far = std::max(far, Norm(p));
                }
            const Planar region{f.Domain().Edges(), Wire()};
            const Vertex d = Normalized(ToUV(f.Map(), onSeam));
            for (const double t : {0.25, 0.5, 0.75})
                if (Locate(region, d * (near + (far - near) * t)) == Where::Inside)
                    return Line(d * near, d * far);
            return std::nullopt;
        }

        // by the nearer of the known candidates, q or its copy a turn on: no distance decides
        bool IsTurnApart(const SurfaceMap &map, const Vertex &p, const Vertex &q) {
            for (const Affine2 &seam : Seams(map))
                for (const Affine2 &g : {seam, seam.Inverse()})
                    if (Norm(g(q) - p) < Norm(q - p))
                        return true;
            return false;
        }

        // the group of each face of split, s imprinted by cuts: a face keeps its index and group, a piece added after them
        // lies in the (u, v) of the face it was cut from
        std::vector<uint32_t> GroupsOfPieces(const Shape3d &s, const Shape3d &split, const std::vector<FaceCurve> &cuts, const std::vector<uint32_t> &group) {
            std::vector<uint32_t> out(group);
            for (uint32_t g = (uint32_t)group.size(); g < (uint32_t)split.Faces().size(); ++g) {
                const Vertex inner = *split.Faces()[g].Domain().Edges().InteriorPoint();
                const auto from = std::find_if(cuts.begin(), cuts.end(), [&](const FaceCurve &c) {
                    return Locate(Planar{s.Faces()[c.face].Domain().Edges(), Wire()}, inner) == Where::Inside;
                });
                if (from == cuts.end())
                    throw std::invalid_argument("MergeFaces: a piece of a face split at a seam lies in none of the faces cut");
                out.push_back(group[from->face]);
            }
            return out;
        }

        // the faces of one surface that share an edge become one face, in the (u, v) of the first of them that holds a
        // seam: each face reaching over that seam's lines is split there first (isSplit: done), each piece then moved by
        // whole turns between them. An edge whose two pictures then land on each other goes; a turn apart it is the joined
        // face's seam. A joined face takes its faces' properties merged, in their order, and their sources (per face of s,
        // handed on to the faces made). Faces join only within one group (per face of s, handed on as the sources)
        Shape3d Merged(const Shape3d &s, FaceSources &sources, std::vector<uint32_t> &group, bool isSplit = false) {
            static Timer timing("planex brep boolean merge faces");
            Region timed(timing);
            const std::vector<Face3d> &faces = s.Faces();
            std::vector<uint32_t> root(faces.size());
            std::iota(root.begin(), root.end(), 0u);
            const auto find = [&](uint32_t f) {
                while (root[f] != f)
                    f = root[f] = root[root[f]];
                return f;
            };
            std::vector<bool> isInside(s.Edges().size(), false);
            std::vector<std::vector<std::pair<uint32_t, uint32_t>>> next(faces.size());
            const auto join = [&](uint32_t e) {
                isInside[e] = true;
                const std::vector<uint32_t> &held = s.Edges()[e].faces;
                const uint32_t a = find(held[0]), b = find(held[1]);
                root[std::max(a, b)] = std::min(a, b);
                next[held[0]].push_back({held[1], e});
                next[held[1]].push_back({held[0], e});
            };
            std::vector<uint32_t> shared, seams;
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e) {
                const std::vector<uint32_t> &held = s.Edges()[e].faces;
                if (held.size() != 2 || held[0] == held[1] || group[held[0]] != group[held[1]])
                    continue;
                const Face3d &f = faces[held[0]], &g = faces[held[1]];
                // two B-spline faces on one surface by knowing: their surfaces' definitions the same (`IsOnOneSurface`'s rule)
                const BSplineMap *fs = std::get_if<BSplineMap>(&f.Map()), *gs = std::get_if<BSplineMap>(&g.Map());
                if (f.Map().index() == g.Map().index() && (fs ? fs->IsSame(*gs) : IsWithinRounding(g, f.Map()) && IsWithinRounding(f, g.Map()))) {
                    // a cone's two pieces are not joined through its seam: the face would reach out of its map's window
                    if (!IsAcrossSeam(f, g, e))
                        join(e);
                    else if (!std::holds_alternative<ConeMap>(f.Map()))
                        seams.push_back(e);
                    shared.push_back(e);
                }
            }
            // across a seam last, between two groups only, and only where every other edge the two faces share lands on itself
            // under the seam's move: a joined face never closes a turn, through this seam or another (a torus's two)
            const auto isClosing = [&](uint32_t e) {
                const std::vector<uint32_t> &held = s.Edges()[e].faces;
                const std::optional<Affine2> g = SeamMotion(faces[held[1]], faces[held[0]], e);
                if (!g)
                    return true;
                for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
                    const std::vector<uint32_t> &other = s.Edges()[k].faces;
                    if (k == e || other.size() != 2 || std::minmax(other[0], other[1]) != std::minmax(held[0], held[1]))
                        continue;
                    if (!LandsOn(*g, PictureOfEdge(faces[held[1]], k), PictureOfEdge(faces[held[0]], k)))
                        return true;
                }
                return false;
            };
            for (const uint32_t e : seams)
                if (find(s.Edges()[e].faces[0]) != find(s.Edges()[e].faces[1]) && !isClosing(e))
                    join(e);
            std::vector<std::optional<uint32_t>> holder(faces.size());
            std::vector<std::vector<HeldSeam>> window(faces.size());
            for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f)
                if (std::optional<uint32_t> &first = holder[find(f)]; !first && !(window[f] = HeldSeams(faces[f])).empty())
                    first = f;
            std::vector<uint32_t> base(faces.size());
            for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f)
                base[f] = holder[find(f)].value_or(find(f));
            const auto isOnCone = [&](uint32_t f) { return !window[base[f]].empty() && std::holds_alternative<ConeMap>(faces[base[f]].Map()); };
            std::vector<std::optional<Affine2>> motion(faces.size());
            for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f)
                if (base[f] != f && isOnCone(f)) {
                    motion[f] = TurnBetween(faces[f], faces[base[f]]);
                    if (!motion[f])
                        return s;
                }
            for (uint32_t r = 0; r < (uint32_t)faces.size(); ++r) {
                if (base[r] != r)
                    continue;
                motion[r] = Affine2{};
                for (std::vector<uint32_t> todo{r}; !todo.empty();) {
                    const uint32_t f = todo.back();
                    todo.pop_back();
                    for (const auto &[g, e] : next[f])
                        if (!motion[g]) {
                            const std::optional<Affine2> step = JoinMotion(faces[g], faces[f], e);
                            if (!step)
                                return s;
                            motion[g] = *motion[f] * *step;
                            todo.push_back(g);
                        }
                }
            }
            for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f)
                if (const std::vector<HeldSeam> &held = window[base[f]]; base[f] != f && !held.empty() && !isOnCone(f)) {
                    const std::optional<Vertex> inner = faces[f].Domain().Edges().InteriorPoint();
                    if (!inner)
                        return s;
                    for (const HeldSeam &seam : held)
                        motion[f] = seam.TurnInto((*motion[f])(*inner)) * *motion[f];
                }
            std::vector<FaceCurve> carriers;
            for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f)
                if (base[f] != f && isOnCone(f)) {
                    const Vector3 onSeam = faces[base[f]].PointAt(MidPointOf(window[base[f]].front().first));
                    if (const std::optional<Edge> carrier = RayAcross(faces[f], onSeam))
                        carriers.push_back({f, *carrier, FaceCurve::Kind::Drawn});
                } else if (base[f] != f) {
                    for (const HeldSeam &seam : window[base[f]])
                        for (const Edge &picture : {seam.first, seam.second})
                            if (const std::optional<Edge> carrier = CarrierAcross(faces[f], motion[f]->Inverse(), picture))
                                carriers.push_back({f, *carrier, FaceCurve::Kind::Drawn});
                }
            if (!carriers.empty()) {
                if (isSplit)
                    throw std::invalid_argument("a face still reaches over the seam of the faces it joins, near " +
                                                PointText(faces[carriers.front().face].PointAt(StartOf(carriers.front().curve))));
                Shape3d split = s;
                split.Imprint(carriers, {}, {}, {}, &sources);
                group = GroupsOfPieces(s, split, carriers, group);
                return Merged(split, sources, group, true);
            }
            for (const uint32_t e : shared)
                if (const std::vector<uint32_t> &held = s.Edges()[e].faces; base[held[0]] == base[held[1]])
                    isInside[e] = !IsTurnApart(faces[base[held[0]]].Map(), (*motion[held[0]])(MidPointOf(PictureOfEdge(faces[held[0]], e))),
                                               (*motion[held[1]])(MidPointOf(PictureOfEdge(faces[held[1]], e))));
            // one face from the faces that meet in an edge taken out, in the base's (u, v) where it is one of them: a face
            // that touches its group's others across a seam only stays a face of its own
            std::iota(root.begin(), root.end(), 0u);
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e)
                if (isInside[e]) {
                    const uint32_t a = find(s.Edges()[e].faces[0]), b = find(s.Edges()[e].faces[1]);
                    root[std::max(a, b)] = std::min(a, b);
                }
            const auto leadOf = [&](uint32_t f) { return find(base[f]) == find(f) ? base[f] : find(f); };
            const auto placed = [&](uint32_t f, const Edge &e) { return leadOf(f) == f ? e : Moved(e, motion[leadOf(f)]->Inverse() * *motion[f]); };
            Shape3d out;
            std::vector<std::optional<uint32_t>> vertexId(s.Vertices().size());
            std::vector<uint32_t> edgeId(s.Edges().size(), 0), faceId(faces.size(), 0);
            const auto vertex = [&](uint32_t v) {
                if (!vertexId[v]) {
                    vertexId[v] = out.AddVertex(s.Vertices()[v].point);
                    out.SetVertexProps(*vertexId[v], s.Vertices()[v].props);
                    out.SetVertexTolerance(*vertexId[v], s.Vertices()[v].tolerance);
                }
                return *vertexId[v];
            };
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e)
                if (const Edge3d &edge = s.Edges()[e]; !isInside[e])
                    edgeId[e] = out.Add(Edge3d{edge.curve, vertex(edge.start), vertex(edge.end), {}, edge.props, edge.tolerance});
            FaceSources joined;
            std::vector<uint32_t> joinedGroup;
            for (uint32_t r = 0; r < (uint32_t)faces.size(); ++r) {
                if (leadOf(r) != r)
                    continue;
                faceId[r] = (uint32_t)out.Faces().size();
                joined.emplace_back();
                joinedGroup.push_back(group[r]);
                Wire w;
                bool isJoined = false;
                Properties props;
                double tolerance = 0.0;
                std::vector<std::optional<std::array<uint32_t, 2>>> ends;
                for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f)
                    if (leadOf(f) == r) {
                        isJoined = isJoined || f != r;
                        props = MergedProperties(props, faces[f].Domain().Props());
                        tolerance = std::max(tolerance, faces[f].Tolerance());
                        joined.back().insert(joined.back().end(), sources[f].begin(), sources[f].end());
                        for (const Edge &e : faces[f].Domain().Edges().Edges()) {
                            const Properties &q = PropsOf(e);
                            if (q && q->edge3d && isInside[*q->edge3d])
                                continue;
                            const Edge moved = placed(f, e);
                            w.Add(q && q->edge3d ? Linked(moved, edgeId[*q->edge3d]) : moved);
                            ends.emplace_back();
                            if (q && q->edge3d) {
                                const Edge3d &edge = s.Edges()[*q->edge3d];
                                ends.back() = s.RunsAlong(f, e) ? std::array{edge.start, edge.end} : std::array{edge.end, edge.start};
                            }
                        }
                    }
                // a face's pictures meet bitwise; the moved ones round off the first's by a turn's rotation, beyond the
                // snap where the motion was found from the pictures: an end then takes its vertex's first picture, the
                // copy of it nearest where a seam repeats it. At a pole every u is the vertex: an end its face's pole line meets
                // keeps its own
                if (isJoined) {
                    SnapEndpoints(w, w.Tol(), [](size_t) { return true; });
                    const auto isOnPoleLine = [&](const Vertex &p) {
                        for (size_t i = 0; i < w.Size(); ++i)
                            if (!ends[i] && (StartOf(w[i]) == p || EndOf(w[i]) == p))
                                return true;
                        return false;
                    };
                    std::map<uint32_t, std::vector<Vertex>> at;
                    for (size_t i = 0; i < w.Size(); ++i)
                        for (const bool isEnd : {false, true})
                            if (ends[i] && !IsClosedEdge(w[i])) {
                                const Vertex p = isEnd ? EndOf(w[i]) : StartOf(w[i]);
                                if (isOnPoleLine(p))
                                    continue;
                                std::vector<Vertex> &known = at[(*ends[i])[isEnd]];
                                const auto same = std::find_if(known.begin(), known.end(), [&](const Vertex &c) { return NearestCopy(faces[r].Map(), c, p) == c; });
                                if (same == known.end())
                                    known.push_back(p);
                                else if (!(*same == p))
                                    Wire::MoveEnd(w[i], isEnd, *same);
                            }
                }
                out.SetFaceProps(out.AddFace(Face3d(faces[r].Map(), Face(std::move(w)))), props);
                out.SetFaceTolerance(faceId[r], tolerance);
            }
            // a joined face keeps its first face's map, and so that face's flag
            for (const Shell3d &shell : s.Shells()) {
                Shell3d kept;
                for (const OrientedFace &o : shell.faces)
                    if (leadOf(o.face) == o.face)
                        kept.faces.push_back({faceId[o.face], o.isReversed});
                out.AddShell(std::move(kept));
            }
            sources = std::move(joined);
            group = std::move(joinedGroup);
            return out;
        }

        Shape3d Merged(const Shape3d &s, FaceSources &sources) {
            std::vector<uint32_t> group(s.Faces().size(), 0);
            return Merged(s, sources, group);
        }

        // a joined edge takes its edges' properties merged, in their order
        Shape3d EdgesJoined(const Shape3d &s) {
            static Timer timing("planex brep boolean join edges");
            Region timed(timing);
            const std::vector<Edge3d> &edges = s.Edges();
            const auto point = [&](uint32_t v) { return s.Vertices()[v].point; };
            const auto pictureOf = [&](uint32_t f, uint32_t e) -> const Edge & { return PictureOfEdge(s.Faces()[f], e); };
            const auto isOneCircle = [&](const Edge3d &a, const Edge3d &b) {
                const Arc3d *x = std::get_if<Arc3d>(&a.curve), *y = std::get_if<Arc3d>(&b.curve);
                const PlaneMap *px = x ? std::get_if<PlaneMap>(&x->map) : nullptr, *py = y ? std::get_if<PlaneMap>(&y->map) : nullptr;
                if (!px || !py)
                    return false;
                const Vector3 c = px->ToXYZ(x->curve.Center());
                const double tol = Tol(Norm(c) + x->curve.Radius());
                return Norm(c - py->ToXYZ(y->curve.Center())) <= tol && std::abs(x->curve.Radius() - y->curve.Radius()) <= tol &&
                       Norm(Cross(px->frame.Normal(), py->frame.Normal())) <= Tol(1.0);
            };
            std::vector<std::vector<uint32_t>> at(s.Vertices().size());
            for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
                if (edges[e].start != edges[e].end) {
                    at[edges[e].start].push_back(e);
                    at[edges[e].end].push_back(e);
                }
            std::vector<uint32_t> root(edges.size());
            std::iota(root.begin(), root.end(), 0u);
            const auto find = [&](uint32_t e) {
                while (root[e] != e)
                    e = root[e] = root[root[e]];
                return e;
            };
            std::vector<bool> isGone(s.Vertices().size(), false);
            for (uint32_t v = 0; v < (uint32_t)at.size(); ++v) {
                if (at[v].size() != 2)
                    continue;
                const Edge3d &a = edges[at[v][0]], &b = edges[at[v][1]];
                std::vector<uint32_t> fa = a.faces, fb = b.faces;
                std::sort(fa.begin(), fa.end());
                std::sort(fb.begin(), fb.end());
                if (fa.size() != 2 || fa != fb || fa[0] == fa[1])
                    continue;
                const Vector3 da = point(a.end) - point(a.start), db = point(b.end) - point(b.start);
                const bool isOneLine = std::holds_alternative<Line3d>(a.curve) && std::holds_alternative<Line3d>(b.curve) &&
                                       Norm(Cross(da, db)) <= Tol(Norm(point(v))) * (Norm(da) + Norm(db));
                if (!isOneLine && !isOneCircle(a, b))
                    continue;
                const auto isDrawn = [&](uint32_t f) {
                    const Edge &p = pictureOf(f, at[v][0]), &q = pictureOf(f, at[v][1]);
                    return p.index() == q.index() && (std::holds_alternative<Line>(p) || std::holds_alternative<Arc>(p));
                };
                // another loop of the face touching the corner: the joined edge would run through that loop's point
                const auto isTouched = [&](uint32_t f) {
                    const Edge &p = pictureOf(f, at[v][0]), &q = pictureOf(f, at[v][1]);
                    const Vertex m = (v == edges[at[v][0]].start) == s.RunsAlong(f, p) ? StartOf(p) : EndOf(p);
                    const double tol = Tol(NormInf(m));
                    for (const Edge &x : s.Faces()[f].Domain().Edges().Edges())
                        if (&x != &p && &x != &q && (StartOf(x).IsClose(m, tol) || EndOf(x).IsClose(m, tol)))
                            return true;
                    return false;
                };
                if (!std::all_of(fa.begin(), fa.end(), isDrawn) || std::any_of(fa.begin(), fa.end(), isTouched))
                    continue;
                isGone[v] = true;
                const uint32_t x = find(at[v][0]), y = find(at[v][1]);
                root[std::max(x, y)] = std::min(x, y);
            }
            if (std::none_of(isGone.begin(), isGone.end(), [](bool b) { return b; }))
                return s;
            const auto walk = [&](uint32_t e, uint32_t v, uint32_t stop) {
                while (isGone[v] && v != stop) {
                    e = at[v][0] == e ? at[v][1] : at[v][0];
                    v = edges[e].start == v ? edges[e].end : edges[e].start;
                }
                return std::pair{e, v};
            };
            // a chain runs from start, the first edge's free corner, through its root to end; a closed one keeps its root's
            // start as both
            struct Chain {
                uint32_t first, last, start, end;
            };
            std::map<uint32_t, Chain> chains;
            const uint32_t none = (uint32_t)s.Vertices().size();
            for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
                if (const uint32_t r = find(e); r != e && !chains.count(r)) {
                    const auto [last, end] = walk(r, edges[r].end, edges[r].start);
                    if (end == edges[r].start && isGone[end]) {
                        isGone[end] = false;
                        chains[r] = {r, last, end, end};
                    } else {
                        const auto [first, start] = walk(r, edges[r].start, none);
                        chains[r] = {first, last, start, end};
                    }
                }
            // from the chain's start to its end
            const auto joined = [&](uint32_t f, uint32_t r) -> Edge {
                const Chain &c = chains.at(r);
                const auto uvAt = [&](uint32_t e, uint32_t v) {
                    const Edge &p = pictureOf(f, e);
                    return (v == edges[e].start) == s.RunsAlong(f, p) ? StartOf(p) : EndOf(p);
                };
                const Edge &own = pictureOf(f, r);
                const bool isAlong = s.RunsAlong(f, own);
                const Vertex from = uvAt(c.first, c.start), to = uvAt(c.last, c.end);
                return std::visit([&](const auto &x) -> Edge {
                    if constexpr (std::is_same_v<std::decay_t<decltype(x)>, Arc>) {
                        // closed where its two ends are one point of this face's own (u, v): on a cone a circle about
                        // the axis runs between the seam's two copies
                        if (from.IsClose(to, Tol(NormInf(from) + NormInf(to))))
                            return Circle(x.Center(), from, x.CCW() == isAlong);
                        return Arc(from, to, x.Center(), x.CCW() == isAlong);
                    } else
                        return Line(from, to);
                }, own);
            };
            Shape3d out;
            std::vector<std::optional<uint32_t>> vertexId(s.Vertices().size());
            const auto vertex = [&](uint32_t v) {
                if (!vertexId[v]) {
                    vertexId[v] = out.AddVertex(point(v));
                    out.SetVertexProps(*vertexId[v], s.Vertices()[v].props);
                    out.SetVertexTolerance(*vertexId[v], s.Vertices()[v].tolerance);
                }
                return *vertexId[v];
            };
            std::vector<Properties> props(edges.size());
            std::vector<double> tolerance(edges.size(), 0.0);
            for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e) {
                props[find(e)] = MergedProperties(props[find(e)], edges[e].props);
                tolerance[find(e)] = std::max(tolerance[find(e)], edges[e].tolerance);
            }
            std::vector<uint32_t> edgeId(edges.size(), 0);
            for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e) {
                const uint32_t r = find(e);
                if (r != e) {
                    edgeId[e] = edgeId[r];
                    continue;
                }
                const auto it = chains.find(e);
                if (it == chains.end()) {
                    edgeId[e] = out.Add(Edge3d{edges[e].curve, vertex(edges[e].start), vertex(edges[e].end), {}, props[e], tolerance[e]});
                    continue;
                }
                const Chain &c = it->second;
                const std::vector<uint32_t> &held = edges[e].faces;
                const uint32_t creator =
                    std::pair{CreatorRank(s.Faces()[held[0]].Map()), held[0]} < std::pair{CreatorRank(s.Faces()[held[1]].Map()), held[1]} ? held[0] : held[1];
                const Curve3d curve =
                    std::visit([&](const auto &x) -> Curve3d { return Mapped<std::decay_t<decltype(x)>>{s.Faces()[creator].Map(), x}; }, joined(creator, e));
                edgeId[e] = out.Add(Edge3d{curve, vertex(c.start), vertex(c.end), {}, props[e], tolerance[e]});
            }
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                const Face3d &face = s.Faces()[f];
                Wire w;
                std::set<uint32_t> drawn;
                for (const Edge &e : face.Domain().Edges().Edges()) {
                    const Properties &q = PropsOf(e);
                    const auto it = q && q->edge3d ? chains.find(find(*q->edge3d)) : chains.end();
                    if (it == chains.end()) {
                        w.Add(q && q->edge3d ? Linked(e, edgeId[*q->edge3d]) : e);
                        continue;
                    }
                    if (!drawn.insert(it->first).second)
                        continue;
                    const Edge &own = pictureOf(f, it->first);
                    Edge picture = s.RunsAlong(f, own) ? joined(f, it->first) : ReversedOf(joined(f, it->first));
                    SetProps(picture, PropsOf(own));
                    w.Add(Linked(picture, edgeId[it->first]));
                }
                out.SetFaceTolerance(out.AddFace(Face3d(face.Map(), Face(std::move(w)))), face.Tolerance());
                out.SetFaceProps(f, face.Domain().Props());
            }
            for (const Shell3d &shell : s.Shells())
                out.AddShell(shell);
            return out;
        }

        // bend: where two faces leave the edge along one direction, which turns ahead about it: the face's normal curvature
        // in its direction into itself, times the side its normal lies to
        struct MaterialUse {
            uint32_t face;
            size_t picture;
            double angle;
            Vector3 direction, outward;
            double bend = 0.0;
        };

        // at an edge more than two of the faces use (their flags facing out of the material), each use paired with the
        // neighbour, about the edge, on the side its material lies (its direction into its face, left of its picture as
        // the face's loop runs, sorted by angle; the material against its outward normal); per edge, none where two or fewer
        std::vector<std::vector<std::array<MaterialUse, 2>>> MaterialPairs(const Shape3d &s, const std::vector<OrientedFace> &held, const std::string &call) {
            std::vector<std::optional<bool>> isReversed(s.Faces().size());
            for (const OrientedFace &o : held)
                isReversed[o.face] = o.isReversed;
            std::vector<std::vector<std::array<MaterialUse, 2>>> pairsOf(s.Edges().size());
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e) {
                std::vector<uint32_t> faces;
                for (const uint32_t f : s.Edges()[e].faces)
                    if (isReversed[f])
                        faces.push_back(f);
                if (faces.size() <= 2)
                    continue;
                std::vector<MaterialUse> uses;
                std::optional<Vector3> axis;
                for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                    if (std::find(faces.begin(), faces.end(), f) == faces.end())
                        continue;
                    const Wire &domain = s.Faces()[f].Domain().Edges();
                    const std::vector<Edge> &pictures = domain.Edges();
                    const std::vector<char> isAgainst = domain.FaceOrientation();
                    for (size_t k = 0; k < pictures.size(); ++k)
                        if (const Properties &q = PropsOf(pictures[k]); q && q->edge3d == e) {
                            const Vertex uv = PointAtFraction(pictures[k], 0.5), t = TangentAtFraction(pictures[k], 0.5) * (isAgainst[k] ? -1.0 : 1.0);
                            const SurfacePartials d = Partials(s.Faces()[f].Map(), uv);
                            if (!axis)
                                axis = Normalized(d.u * t.x + d.v * t.y);
                            const Vector3 along = d.u * -t.y + d.v * t.x, second = d.uu * (t.y * t.y) - d.uv * (2.0 * t.x * t.y) + d.vv * (t.x * t.x);
                            const Vector3 into = Normalized(along - *axis * Dot(along, *axis)), normal = Normal(s.Faces()[f].Map(), uv);
                            uses.push_back({f, k, 0.0, into, normal * (*isReversed[f] ? -1.0 : 1.0),
                                            Dot(second, normal) / Dot(along, along) * Dot(normal, Cross(*axis, into))});
                        }
                }
                const Vector3 x = uses.front().direction, y = Cross(*axis, x);
                for (MaterialUse &u : uses)
                    u.angle = std::atan2(Dot(u.direction, y), Dot(u.direction, x));
                // one direction: angles equal within rounding
                std::sort(uses.begin(), uses.end(), [](const MaterialUse &a, const MaterialUse &b) {
                    return std::abs(a.angle - b.angle) <= ssi::PointRounding(0.0) ? a.bend < b.bend : a.angle < b.angle;
                });
                const size_t m = uses.size();
                std::vector<size_t> partner(m);
                for (size_t k = 0; k < m; ++k)
                    partner[k] = Dot(Cross(*axis, uses[k].direction), uses[k].outward) < 0.0 ? (k + 1) % m : (k + m - 1) % m;
                for (size_t k = 0; k < m; ++k)
                    if (partner[partner[k]] != k)
                        throw std::invalid_argument(call + ": at an edge of " + std::to_string(m) + " uses the faces' material does not pair up, near " +
                                                    PointText(s.Faces()[uses[k].face].PointAt(PointAtFraction(s.Faces()[uses[k].face].Domain().Edges().Edges()[uses[k].picture], 0.5))));
                for (size_t k = 0; k < m; ++k)
                    if (k < partner[k])
                        pairsOf[e].push_back({uses[k], uses[partner[k]]});
            }
            return pairsOf;
        }

        // solids that meet only along an edge or at a point are two solids sharing nothing. At an edge
        // of more than two uses the uses paired by their material (`MaterialPairs`); a pair of two faces keeps a copy of the
        // edge, and so does a seam (one face's two sides a period apart); one face's two sides lying on each other are a
        // slit that separates nothing and goes; a vertex the parts share is copied for each
        Shape3d Separated(const Shape3d &s, const std::string &call) {
            std::vector<OrientedFace> all;
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
                all.push_back({f, false});
            for (const Shell3d &shell : s.Shells())
                for (const OrientedFace &o : shell.faces)
                    all[o.face].isReversed = o.isReversed;
            // (edge, face, picture) to the pair's own copy of the edge, none for a slit's picture
            std::map<std::tuple<uint32_t, uint32_t, size_t>, std::optional<size_t>> paired;
            const std::vector<std::vector<std::array<MaterialUse, 2>>> pairsOf = MaterialPairs(s, all, call);
            DisjointSets part(s.Faces().size());
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e) {
                const std::vector<uint32_t> &faces = s.Edges()[e].faces;
                if (faces.size() <= 2)
                    for (size_t k = 1; k < faces.size(); ++k)
                        part.Join(faces[0], faces[k]);
                for (const std::array<MaterialUse, 2> &pair : pairsOf[e])
                    part.Join(pair[0].face, pair[1].face);
            }
            const auto component = [&](uint32_t f) { return part.Find(f); };
            std::vector<size_t> owner(s.Vertices().size(), (size_t)-1);
            bool isShared = std::any_of(pairsOf.begin(), pairsOf.end(), [](const auto &p) { return !p.empty(); });
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size() && !isShared; ++e)
                for (const uint32_t f : s.Edges()[e].faces)
                    for (const uint32_t v : {s.Edges()[e].start, s.Edges()[e].end}) {
                        if (owner[v] == (size_t)-1)
                            owner[v] = component(f);
                        isShared = isShared || owner[v] != component(f);
                    }
            if (!isShared)
                return s;
            Shape3d out;
            std::map<std::pair<uint32_t, size_t>, uint32_t> vertexCopy;
            const auto vertex = [&](uint32_t v, size_t at) {
                const auto [it, isNew] = vertexCopy.try_emplace({v, at}, 0);
                if (isNew) {
                    it->second = out.AddVertex(s.Vertices()[v].point);
                    out.SetVertexProps(it->second, s.Vertices()[v].props);
                    out.SetVertexTolerance(it->second, s.Vertices()[v].tolerance);
                }
                return it->second;
            };
            const auto copy = [&](uint32_t e, size_t at) {
                const Edge3d &edge = s.Edges()[e];
                return out.Add(Edge3d{edge.curve, vertex(edge.start, at), vertex(edge.end, at), {}, edge.props, edge.tolerance});
            };
            // one face's two pictures lying on each other in (u, v); a seam's lie a period apart
            const auto isSlit = [&](const std::array<MaterialUse, 2> &pair) {
                if (pair[0].face != pair[1].face)
                    return false;
                const Wire &domain = s.Faces()[pair[0].face].Domain().Edges();
                return Norm(PointAtFraction(domain.Edges()[pair[0].picture], 0.5) - PointAtFraction(domain.Edges()[pair[1].picture], 0.5)) <= domain.Tol();
            };
            std::vector<std::optional<uint32_t>> edgeId(s.Edges().size());
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e) {
                const Edge3d &edge = s.Edges()[e];
                if (!pairsOf[e].empty()) {
                    for (const std::array<MaterialUse, 2> &pair : pairsOf[e]) {
                        const std::optional<size_t> id = isSlit(pair) ? std::nullopt : std::optional<size_t>(copy(e, component(pair[0].face)));
                        for (const MaterialUse &u : pair)
                            paired[{e, u.face, u.picture}] = id;
                    }
                    continue;
                }
                edgeId[e] = copy(e, edge.faces.empty() ? (size_t)-1 : component(edge.faces[0]));
            }
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                const Face3d &face = s.Faces()[f];
                const std::vector<Edge> &pictures = face.Domain().Edges().Edges();
                Wire w;
                for (size_t k = 0; k < pictures.size(); ++k) {
                    const Properties &q = PropsOf(pictures[k]);
                    if (!q || !q->edge3d) {
                        w.Add(pictures[k]);
                        continue;
                    }
                    if (const auto it = paired.find({*q->edge3d, f, k}); it != paired.end()) {
                        if (it->second)
                            w.Add(Linked(pictures[k], (uint32_t)*it->second));
                        continue;
                    }
                    w.Add(Linked(pictures[k], *edgeId[*q->edge3d]));
                }
                out.SetFaceTolerance(out.AddFace(Face3d(face.Map(), Face(std::move(w)))), face.Tolerance());
                out.SetFaceProps(f, face.Domain().Props());
            }
            for (const Shell3d &shell : s.Shells())
                out.AddShell(shell);
            return out;
        }

        // each piece kept on its side of the other (pieces on one surface: a's kept where keepA holds same or opposite, b's
        // where keepB does), the kept faces joined by identity and assembled into shells and solids; a solid takes the
        // properties of a's solids its faces come from, and b's unless b's faces join inside out (a subtraction's tool)
        Shape3d Combined(const Shape3d &a, const Shape3d &b, const std::set<Side> &keepA, const std::set<Side> &keepB, bool isBInsideOut, const std::string &call) {
            static Timer timing("planex brep boolean");
            Region timed(timing);
            a.RefuseInner(call);
            b.RefuseInner(call);
            // an operand with nothing in it (two solids apart, intersected): all of the other lies outside it
            const auto isEmpty = [](const Shape3d &s) { return s.Faces().empty() && s.Edges().empty() && s.Vertices().empty(); };
            if (isEmpty(a) || isEmpty(b))
                return !isEmpty(a) && keepA.contains(Side::Outside) ? a : !isEmpty(b) && keepB.contains(Side::Outside) ? b : Shape3d();
            Shape3d sa = a, sb = b;
            const auto [madeA, madeB] = Imprinted(sa, sb, call);
            const Pairs pairs = OnOneSurface(sa, sb);
            const std::vector<bool> dropA = Dropped(sa, SidedPieces(sa, madeA, sb, pairs, call), keepA);
            const std::vector<bool> dropB = Dropped(sb, SidedPieces(sb, madeB, sa, Swapped(pairs), call), keepB);
            const FaceSources fromA = sa.Sources(0), fromB = isBInsideOut ? FaceSources{} : sb.Sources(1);
            sa.Disassemble();
            sb.Disassemble();
            Shape3dBuilder builder(sa, call, dropA, fromA);
            builder.Join(sb, dropB, isBInsideOut, fromB);
            if (!a.Solids().empty() && !b.Solids().empty())
                builder.JoinCopies();
            FaceSources sources;
            Shape3d built = builder.Build(nullptr, &sources);
            Shape3d merged = Merged(built, sources);
            Shape3d out = EdgesJoined(merged);
            out = Separated(out, call);
            out.Assemble();
            out.TakeSolidProps(sources);
            if (!a.Solids().empty() || !b.Solids().empty())
                RefuseOpenShell(out, call);
            RefuseDoubleCover(out, call);
            RefuseUnchecked(out, call);
            return out;
        }

        // an operand is its solids' union; a shape with a face in no solid is taken as it is
        Shape3d United(const Shape3d &s, const std::string &call) {
            std::vector<bool> isInSolid(s.Faces().size(), false);
            std::vector<BBox3> boxes;
            for (const Solid3d &solid : s.Solids()) {
                BBox3 box;
                for (const OrientedShell &l : solid.shells) {
                    box.Grow(s.Shells()[l.shell].Box(s));
                    for (const OrientedFace &o : s.Shells()[l.shell].faces)
                        isInSolid[o.face] = true;
                }
                boxes.push_back(box);
            }
            bool isMet = false;
            for (size_t i = 0; i < boxes.size(); ++i)
                for (size_t j = i + 1; j < boxes.size(); ++j)
                    isMet = isMet || boxes[i].Overlaps(boxes[j], ssi::fitTolerance);
            if (!isMet || std::ranges::find(isInSolid, false) != isInSolid.end())
                return s;
            std::optional<Shape3d> out;
            for (const Solid3d &solid : s.Solids()) {
                std::vector<bool> isDropped(s.Faces().size(), true);
                for (const OrientedShell &l : solid.shells)
                    for (const OrientedFace &o : s.Shells()[l.shell].faces)
                        isDropped[o.face] = false;
                Shape3d one = Shape3dBuilder(s, call, isDropped).Build();
                out = out ? Combined(*out, one, {Side::Outside, Side::Same}, {Side::Outside}, false, call) : std::move(one);
            }
            return *out;
        }

    }

    // where faces lie on one surface: the same way, a's kept; opposite (touching), both dropped
    Shape3d Unite(const Shape3d &a, const Shape3d &b) {
        return Combined(United(a, "Unite"), United(b, "Unite"), {Side::Outside, Side::Same}, {Side::Outside}, false, "Unite");
    }

    namespace {

        // two B-spline faces sharing a vertex that their surfaces' poles prove the only point they meet in
        bool AreApartButCorner(const Shape3d &s, uint32_t f, uint32_t g) {
            const BSplineMap *a = std::get_if<BSplineMap>(&s.Faces()[f].Map()), *b = std::get_if<BSplineMap>(&s.Faces()[g].Map());
            if (!a || !b)
                return false;
            std::set<uint32_t> ofF, ofG;
            for (const Edge3d &e : s.Edges()) {
                if (std::ranges::count(e.faces, f) > 0)
                    ofF.insert({e.start, e.end});
                if (std::ranges::count(e.faces, g) > 0)
                    ofG.insert({e.start, e.end});
            }
            for (const uint32_t v : ofF)
                if (ofG.count(v) > 0 && ssi::AreApartButBorder(*a, *b, s.Vertices()[v].point, s.Vertices()[v].point).value_or(false))
                    return true;
            return false;
        }

        // two B-spline faces sharing one edge, a whole border of both surfaces, that their poles do not prove the only
        // place they meet in
        bool IsJoinUnproven(const Shape3d &s, uint32_t f, uint32_t g) {
            const BSplineMap *a = std::get_if<BSplineMap>(&s.Faces()[f].Map()), *b = std::get_if<BSplineMap>(&s.Faces()[g].Map());
            if (!a || !b)
                return false;
            std::vector<const Edge3d *> shared;
            for (const Edge3d &e : s.Edges())
                if (std::ranges::count(e.faces, f) > 0 && std::ranges::count(e.faces, g) > 0)
                    shared.push_back(&e);
            if (shared.size() != 1)
                return false;
            const std::optional<bool> isApart = ssi::AreApartButBorder(*a, *b, s.Vertices()[shared[0]->start].point, s.Vertices()[shared[0]->end].point);
            return isApart && !*isApart;
        }

    }

    namespace {

        // group: per face of s, handed on per face made
        Shape3d MergedWithin(const Shape3d &s, std::vector<uint32_t> &group) {
            FaceSources sources = s.Sources(0);
            Shape3d out = EdgesJoined(Merged(s, sources, group));
            if (!s.Solids().empty()) {
                out.Assemble();
                out.TakeSolidProps(sources);
                RefuseOpenShell(out, "MergeFaces");
            }
            RefuseUnchecked(out, "MergeFaces");
            return out;
        }

        std::string FacesText(const std::vector<uint32_t> &faces) {
            std::string out;
            for (size_t k = 0; k < std::min<size_t>(faces.size(), 3); ++k)
                out += (out.empty() ? "Face." : ", Face.") + std::to_string(faces[k] + 1);
            return faces.size() > 3 ? out + " and " + std::to_string(faces.size() - 3) + " more" : out;
        }

    }

    // px3.MergeFaces on the own kernel: every set of touching faces on one surface one face, as the Booleans merge them
    Shape3d FacesMerged(const Shape3d &s) {
        std::vector<uint32_t> group(s.Faces().size(), 0);
        return MergedWithin(s, group);
    }

    // px3.MergeFaces of chosen groups: each group's faces one face, the other faces as they are
    Shape3d FacesMerged(const Shape3d &s, const std::vector<std::vector<uint32_t>> &groups) {
        const uint32_t n = (uint32_t)groups.size();
        std::vector<uint32_t> group(s.Faces().size());
        std::iota(group.begin(), group.end(), n);
        for (uint32_t k = 0; k < n; ++k)
            for (const uint32_t f : groups[k]) {
                if (group[f] < k)
                    throw std::invalid_argument("MergeFaces: Face." + std::to_string(f + 1) + " is in two groups; give each face in one group");
                group[f] = k;
            }
        Shape3d out = MergedWithin(s, group);
        for (uint32_t k = 0; k < n; ++k)
            if (std::ranges::count(group, k) > 1)
                throw std::invalid_argument("MergeFaces: " + FacesText(groups[k]) + " do not become one face: they do not lie on one surface or "
                                            "do not touch along an edge that only they hold");
        return out;
    }

    // the sheets' faces in one shape. Each shape's edges are split at the other's vertices lying on them (a guide split
    // into pieces for one sheet runs whole in the other), then each edge of both sheets' (the same ends, the same course)
    // is one edge of their faces. Two faces of the two sheets that share no edge and cut each other are a crossing,
    // refused; a pair sharing an edge is not cut (the full cut of two B-spline faces along a shared edge is not built):
    // where it is a whole border of both B-spline surfaces their poles must prove it the only place they meet, else the
    // pair is refused; nor a pair sharing a corner its surfaces' poles prove the only point they meet in
    Shape3d Sewn(const Shape3d &a, const Shape3d &b) {
        a.RefuseInner("Unify");
        b.RefuseInner("Unify");
        Shape3dBuilder builder(a, "Unify");
        builder.SplitAt(b.VertexPoints());
        Shape3dBuilder other(b, "Unify");
        other.SplitAt(a.VertexPoints());
        builder.Join(other.Build(), std::vector<bool>(b.Faces().size(), false), false);
        builder.JoinShells();
        Shape3d out = builder.Build();
        out.OrientSheets();
        const uint32_t first = (uint32_t)a.Faces().size();
        for (uint32_t f = 0; f < first; ++f)
            for (uint32_t g = first; g < (uint32_t)out.Faces().size(); ++g) {
                if (!out.Faces()[f].Box().Overlaps(out.Faces()[g].Box(), ssi::fitTolerance))
                    continue;
                if (out.AreJoined(f, g)) {
                    if (IsJoinUnproven(out, f, g))
                        throw std::invalid_argument("Unify: two surfaces sharing an edge are not proven to meet only along it on px3's own kernel yet; let them meet along shared guides only");
                    continue;
                }
                if (!AreApartButCorner(out, f, g) && out.FacesCross(f, g))
                    throw std::invalid_argument("Unify: surfaces crossing each other are not united on px3's own kernel yet; give each surface its own part, or let them meet along shared guides only");
            }
        return out;
    }

    // where faces lie on one surface: the same way, a's kept; opposite (only touching), both dropped
    Shape3d Intersect(const Shape3d &a, const Shape3d &b) {
        return Combined(United(a, "Intersect"), United(b, "Intersect"), {Side::Inside, Side::Same}, {Side::Inside}, false, "Intersect");
    }

    // where faces lie on one surface: the same way, both dropped (b takes that material); opposite (touching), a's kept
    Shape3d Subtract(const Shape3d &a, const Shape3d &b) {
        return Combined(United(a, "Subtract"), United(b, "Subtract"), {Side::Outside, Side::Opposite}, {Side::Inside}, true, "Subtract");
    }

    // the solids of each group take their own operand's solids' properties: a wall the two share is a face of both, and a
    // contact an edge or a vertex of both
    Shape3d Glue(const Shape3d &a, const Shape3d &b) {
        static Timer timing("planex brep glue");
        Region timed(timing);
        a.RefuseInner("Glue");
        b.RefuseInner("Glue");
        Shape3d sa = a, sb = b;
        const auto [madeA, madeB] = Imprinted(sa, sb, "Glue", true);
        const Pairs pairs = OnOneSurface(sa, sb);
        const std::vector<std::pair<Shell3d, Side>> piecesA = SidedPieces(sa, madeA, sb, pairs, "Glue"), piecesB = SidedPieces(sb, madeB, sa, Swapped(pairs), "Glue");
        const std::vector<bool> dropA = Dropped(sa, piecesA, {Side::Outside, Side::Opposite}), isTouching = FacesOn(sa, piecesA, Side::Opposite);
        const std::vector<bool> dropB = FacesOn(sb, piecesB, Side::Opposite), isInside = FacesOn(sb, piecesB, Side::Inside);
        const FaceSources fromA = sa.Sources(0), fromB = sb.Sources(1);
        const std::vector<std::map<uint32_t, bool>> outOfA = MaterialFlags(sa);
        sa.Disassemble();
        sb.Disassemble();
        Shape3dBuilder builder(sa, "Glue", dropA, fromA);
        for (uint32_t f = 0, n = 0; f < (uint32_t)dropA.size(); ++f)
            if (!dropA[f]) {
                if (isTouching[f])
                    builder.MarkTouched(n);
                ++n;
            }
        builder.Join(sb, dropB, false, fromB);
        if (!a.Solids().empty() && !b.Solids().empty())
            builder.JoinCopies();
        FaceSources sources;
        Shape3d out = builder.Build(nullptr, &sources);
        const std::vector<bool> isReversed = ReversedFaces(out);
        // a group per solid of a (a wall two of them share in both, its flag in each facing out of that one's material), b
        // last; a wall a and b share faces out of each: its flag in b's shell is the other way
        const size_t solidsA = std::max<size_t>(1, a.Solids().size());
        std::vector<std::vector<OrientedFace>> groups(solidsA + 1);
        std::vector<std::vector<size_t>> groupsOf(out.Faces().size());
        uint32_t n = 0;
        for (uint32_t f = 0; f < (uint32_t)dropA.size(); ++f)
            if (!dropA[f]) {
                if (fromA[f].empty())
                    groupsOf[n].push_back(0);
                for (const FaceSource &x : fromA[f])
                    groupsOf[n].push_back(x.solid);
                // a face of one solid keeps the built shell's flag; a wall's ReversedFaces is its last shell's
                for (const size_t g : groupsOf[n])
                    groups[g].push_back({n, groupsOf[n].size() > 1 ? outOfA[g].at(f) : isReversed[n]});
                if (isTouching[f])
                    groups[solidsA].push_back({n, !isReversed[n]});
                ++n;
            }
        std::vector<uint32_t> inside;
        for (uint32_t f = 0; f < (uint32_t)sb.Faces().size(); ++f)
            if (!dropB[f]) {
                if (isInside[f])
                    inside.push_back(n);
                groups[solidsA].push_back({n, isReversed[n]});
                ++n;
            }
        for (const uint32_t f : inside)
            groups[solidsA == 1 ? 0 : InsideGroup(a, out, groupsOf, inside, f)].push_back({f, !isReversed[f]});
        // a solid touching itself along a contact (a ball inside a cylinder of its radius: the cylinder less the ball is two
        // pieces meeting along the circle): at an edge a group's faces use more than twice, only the faces its material
        // pairs are joined, the pieces sharing the edge and its vertices
        std::vector<std::map<uint32_t, std::vector<std::pair<uint32_t, uint32_t>>>> joined(groups.size());
        for (size_t g = 0; g < groups.size(); ++g) {
            const std::vector<std::vector<std::array<MaterialUse, 2>>> pairs = MaterialPairs(out, groups[g], "Glue");
            for (uint32_t e = 0; e < (uint32_t)pairs.size(); ++e)
                for (const std::array<MaterialUse, 2> &pair : pairs[e])
                    joined[g][e].emplace_back(pair[0].face, pair[1].face);
        }
        std::vector<uint32_t> groupOf;
        out.Assemble(groups, &groupOf, &joined);
        std::vector<uint32_t> operandOf;
        for (const uint32_t g : groupOf)
            operandOf.push_back(g < solidsA ? 0 : 1);
        out.TakeSolidProps(sources, operandOf);
        for (uint32_t k = 0; solidsA > 1 && k < (uint32_t)groupOf.size(); ++k)
            if (groupOf[k] < solidsA)
                out.SetSolidProps(k, a.Solids()[groupOf[k]].props);
        if (!a.Solids().empty() || !b.Solids().empty())
            RefuseOpenShell(out, "Glue");
        RefuseDoubleCover(out, "Glue");
        RefuseUnchecked(out, "Glue");
        return out;
    }

    namespace {

        // how a face leaves the middle of a picture of its outline: the direction into it (left of the picture as the loop runs), square to the
        // edge, and its second derivative that way per squared length
        struct FaceLeaving {
            Vector3 into, bend;
        };
        FaceLeaving LeavingOf(const Face3d &f, const Edge &picture, bool isAgainst) {
            const Vertex uv = PointAtFraction(picture, 0.5), t = TangentAtFraction(picture, 0.5) * (isAgainst ? -1.0 : 1.0);
            const SurfacePartials d = Partials(f.Map(), uv);
            const Vector3 axis = Normalized(d.u * t.x + d.v * t.y), along = d.u * -t.y + d.v * t.x;
            const Vector3 second = d.uu * (t.y * t.y) - d.uv * (2.0 * t.x * t.y) + d.vv * (t.x * t.x);
            return {along - axis * Dot(along, axis), second / Dot(along, along)};
        }

    }

    // a's pieces joined through the edges no kept cutter piece bounds; a piece of a beside a kept cutter piece joined to
    // that piece's side it lies on (the direction into its face along the cutter's outward normal or against it), so each
    // side of a cutter piece closes one piece of a. The cut edges of a and of the cutter are told apart by their cut and
    // their ends
    std::vector<SplitPiece> CutPieces(const Shape3d &a, const Shape3d &cutter, const std::string &call) {
        static Timer timing("planex brep split");
        Region timed(timing);
        a.RefuseInner(call);
        cutter.RefuseInner(call);
        for (const Solid3d &solid : a.Solids())
            if (solid.shells.size() > 1)
                throw std::invalid_argument(call + ": a solid with a cavity is not split yet");
        const bool isSolid = !a.Solids().empty();
        std::vector<uint32_t> bodyOf(a.Faces().size(), 0);
        if (isSolid) {
            for (uint32_t k = 0; k < (uint32_t)a.Solids().size(); ++k)
                for (const OrientedShell &l : a.Solids()[k].shells)
                    for (const OrientedFace &o : a.Shells()[l.shell].faces)
                        bodyOf[o.face] = k;
        } else
            for (uint32_t h = 0; h < (uint32_t)a.Shells().size(); ++h)
                for (const OrientedFace &o : a.Shells()[h].faces)
                    bodyOf[o.face] = h;
        // operand 0, solid: the face's index in a
        FaceSources origin(a.Faces().size());
        for (uint32_t f = 0; f < (uint32_t)a.Faces().size(); ++f)
            origin[f] = {{0, f, nullptr}};
        Shape3d sa = a, sb = cutter;
        const auto [madeA, madeB] = Imprinted(sa, sb, call, false, &origin);
        std::set<uint32_t> isMadeA(madeA.begin(), madeA.end());
        const std::set<uint32_t> isMadeB(madeB.begin(), madeB.end());
        const std::vector<bool> isOutA = ReversedFaces(sa), isOutB = ReversedFaces(sb);
        constexpr size_t none = (size_t)-1;
        std::vector<Shell3d> kept;
        std::vector<size_t> keptOf(sb.Faces().size(), none);
        if (isSolid)
            for (const Shell3d &shell : sb.Shells()) {
                const std::vector<Shell3d> pieces = sb.Pieces(shell, madeB);
                const std::vector<std::optional<Where>> sides = sb.Sides(pieces, sa);
                for (size_t k = 0; k < pieces.size(); ++k) {
                    if (sides[k] != Where::Inside)
                        continue;
                    const std::map<uint32_t, std::vector<std::pair<uint32_t, bool>>> uses = sb.EdgeUses(pieces[k]);
                    if (std::any_of(uses.begin(), uses.end(), [&](const auto &u) { return u.second.size() == 1 && !isMadeB.contains(u.first); }))
                        continue;
                    for (const OrientedFace &o : pieces[k].faces)
                        keptOf[o.face] = kept.size();
                    kept.push_back(pieces[k]);
                }
            }
        std::map<uint32_t, std::vector<uint32_t>> edgesOfCut;
        const auto takeCuts = [&](const std::vector<Edge> &on) {
            for (const Edge &e : on)
                if (const Properties &q = PropsOf(e); q && q->edge3d && q->cut)
                    edgesOfCut[*q->cut].push_back(*q->edge3d);
        };
        for (const Face3d &f : sb.Faces()) {
            takeCuts(f.Domain().Edges().Edges());
            takeCuts(f.Inner());
        }
        const auto isSame = [](const Vector3 &p, const Vector3 &q) { return Norm(p - q) <= ssi::fitTolerance; };
        // by the course where no edge of the cutter has the cut's number: a's own edge lying on the cutter (it has none), and an edge parts of
        // a hold a copy of each (drawn on the cutter once, with one copy's number)
        const auto twin = [&](uint32_t e, std::optional<uint32_t> cut) -> std::optional<uint32_t> {
            const Vector3 &p = sa.Vertices()[sa.Edges()[e].start].point, &q = sa.Vertices()[sa.Edges()[e].end].point;
            const auto hasItsEnds = [&](uint32_t g) {
                const Vector3 &r = sb.Vertices()[sb.Edges()[g].start].point, &t = sb.Vertices()[sb.Edges()[g].end].point;
                return (isSame(p, r) && isSame(q, t)) || (isSame(p, t) && isSame(q, r));
            };
            for (uint32_t g : cut ? edgesOfCut[*cut] : std::vector<uint32_t>{})
                if (hasItsEnds(g))
                    return g;
            const Vector3 middle = sa.Edges()[e].PointAtFraction(0.5);
            for (uint32_t g : madeB)
                if (const Edge3d &c = sb.Edges()[g]; hasItsEnds(g) && Norm(c.PointAtFraction(c.NearestFraction(middle)) - middle) <= 2.0 * ssi::fitTolerance)
                    return g;
            return std::nullopt;
        };
        // a wall of a flush with the cutter closes its piece itself; at an edge where a kept cutter piece goes on from it (a reflex edge) the piece ends
        std::set<uint32_t> isFlush;
        if (isSolid)
            for (const auto &[fa, fb] : OnOneSurface(sa, sb))
                isFlush.insert(fa);
        if (isSolid)
            for (const uint32_t w : isFlush)
                for (const Edge &e : sa.Faces()[w].Domain().Edges().Edges())
                    if (const Properties &q = PropsOf(e); q && q->edge3d)
                        if (const std::optional<uint32_t> g = twin(*q->edge3d, q->cut);
                            g && std::any_of(sb.Edges()[*g].faces.begin(), sb.Edges()[*g].faces.end(), [&](uint32_t h) { return keptOf[h] != none; }))
                            isMadeA.insert(*q->edge3d);
        std::vector<Shell3d> parts;
        std::vector<size_t> partOf(sa.Faces().size(), none);
        for (const Shell3d &shell : sa.Shells())
            for (Shell3d &piece : sa.Pieces(shell, std::vector<uint32_t>(isMadeA.begin(), isMadeA.end()))) {
                for (const OrientedFace &o : piece.faces)
                    partOf[o.face] = parts.size();
                parts.push_back(std::move(piece));
            }
        DisjointSets joined(parts.size() + 2 * kept.size());
        std::vector<int> sideOf(parts.size(), 0);
        std::vector<uint32_t> open;
        for (size_t i = 0; i < parts.size(); ++i)
            for (const OrientedFace &o : parts[i].faces) {
                const Face3d &f = sa.Faces()[o.face];
                const Wire &domain = f.Domain().Edges();
                const std::vector<Edge> &pictures = domain.Edges();
                const std::vector<char> isAgainst = domain.FaceOrientation();
                for (size_t k = 0; k < pictures.size(); ++k) {
                    const Properties &q = PropsOf(pictures[k]);
                    if (!q || !q->edge3d || !isMadeA.contains(*q->edge3d))
                        continue;
                    const std::optional<uint32_t> g = twin(*q->edge3d, q->cut);
                    std::vector<uint32_t> beside = g ? sb.Edges()[*g].faces : std::vector<uint32_t>{};
                    if (std::any_of(beside.begin(), beside.end(), [&](uint32_t h) { return keptOf[h] != none; }))
                        std::erase_if(beside, [&](uint32_t h) { return keptOf[h] == none; });
                    if (beside.empty() || (isSolid && keptOf[beside.front()] == none)) {
                        open.push_back(*q->edge3d);
                        continue;
                    }
                    const Vertex uv = PointAtFraction(pictures[k], 0.5);
                    const Vector3 m = f.PointAt(uv), material = Normalized(f.NormalAt(uv)) * (isOutA[o.face] ? 1.0 : -1.0);
                    const FaceLeaving own = LeavingOf(f, pictures[k], isAgainst[k]);
                    std::optional<uint32_t> at = beside.front();
                    // of kept cutter faces on both sides of the edge the one next to the face about the edge, on the side its material lies
                    if (isSolid && beside.size() > 1) {
                        const Vector3 x = Normalized(own.into);
                        double least = std::numeric_limits<double>::infinity();
                        for (const uint32_t h : beside) {
                            const Wire &outline = sb.Faces()[h].Domain().Edges();
                            const std::vector<char> isOutlineAgainst = outline.FaceOrientation();
                            for (size_t j = 0; j < outline.Edges().size(); ++j)
                                if (const Properties &p = PropsOf(outline.Edges()[j]); p && p->edge3d == *g) {
                                    const Vector3 c = LeavingOf(sb.Faces()[h], outline.Edges()[j], isOutlineAgainst[j]).into;
                                    const double turn = std::atan2(Dot(c, material), Dot(c, x)), angle = turn < 0.0 ? turn + 2.0 * std::numbers::pi : turn;
                                    if (angle < least) {
                                        least = angle;
                                        at = h;
                                    }
                                }
                        }
                    }
                    const Face3d &c = sb.Faces()[*at];
                    const Vector3 n = Normalized(c.NormalAt(c.UVOf(m))) * (isOutB[*at] ? -1.0 : 1.0);
                    double s = Dot(Normalized(own.into), n);
                    // along the cutter: a flush wall by its material's side, another face touching it there by the side it bends to
                    if (std::abs(s) <= ssi::PointRounding(0.0) && isFlush.contains(o.face))
                        s = Dot(material, n);
                    else if (std::abs(s) <= ssi::PointRounding(0.0) && g) {
                        const Wire &outline = c.Domain().Edges();
                        for (size_t j = 0; j < outline.Edges().size(); ++j)
                            if (const Properties &p = PropsOf(outline.Edges()[j]); p && p->edge3d == *g)
                                s = Dot(own.bend - LeavingOf(c, outline.Edges()[j], false).bend, n);
                    }
                    if (std::abs(s) <= ssi::PointRounding(0.0))
                        throw std::invalid_argument(call + ": a face runs along the cutter at a cut, at " + PointText(m));
                    const int side = s > 0.0 ? 1 : -1;
                    if (isSolid)
                        joined.Join(i, parts.size() + 2 * keptOf[*at] + (side > 0 ? 0 : 1));
                    else
                        sideOf[i] = sideOf[i] == 0 || sideOf[i] == side ? side : 2;
                }
            }
        for (uint32_t e : open)
            for (uint32_t f : sa.Edges()[e].faces)
                if (partOf[f] != none && partOf[sa.Edges()[e].faces.front()] != none)
                    joined.Join(partOf[sa.Edges()[e].faces.front()], partOf[f]);
        const FaceSources fromA = sa.Sources(0);
        sa.Disassemble();
        sb.Disassemble();
        std::map<size_t, size_t> pieceAt;
        std::vector<std::vector<size_t>> members;
        for (size_t i = 0; i < parts.size(); ++i) {
            const auto [it, isNew] = pieceAt.try_emplace(joined.Find(i), members.size());
            if (isNew)
                members.emplace_back();
            members[it->second].push_back(i);
        }
        std::vector<SplitPiece> out;
        for (const std::vector<size_t> &member : members) {
            SplitPiece piece;
            std::vector<bool> dropA(sa.Faces().size(), true), dropUp(sb.Faces().size(), true), dropDown(sb.Faces().size(), true);
            std::set<uint32_t> from;
            for (size_t i : member)
                for (const OrientedFace &o : parts[i].faces) {
                    dropA[o.face] = false;
                    for (const FaceSource &x : origin[o.face])
                        from.insert(x.solid);
                }
            int sides = 0;
            for (size_t j = 0; j < kept.size(); ++j)
                for (int up = 0; up < 2; ++up)
                    if (joined.Find(parts.size() + 2 * j + (size_t)(1 - up)) == joined.Find(member.front())) {
                        sides |= up ? 1 : 2;
                        for (const OrientedFace &o : kept[j].faces)
                            (up ? dropUp : dropDown)[o.face] = false;
                    }
            if (!isSolid)
                sides = sideOf[member.front()] == 1 ? 1 : sideOf[member.front()] == -1 ? 2 : 3;
            piece.side = sides == 1 ? 1 : sides == 2 ? -1 : 0;
            piece.faces.assign(from.begin(), from.end());
            piece.body = bodyOf[piece.faces.front()];
            Shape3dBuilder builder(sa, call, dropA, fromA);
            // the material on the side the cutter's normal points to: its faces face against it
            if (std::find(dropUp.begin(), dropUp.end(), false) != dropUp.end())
                builder.Join(sb, dropUp, true);
            if (std::find(dropDown.begin(), dropDown.end(), false) != dropDown.end())
                builder.Join(sb, dropDown, false);
            if (isSolid)
                builder.JoinCopies();
            FaceSources sources;
            const Shape3d built = builder.Build(nullptr, &sources);
            piece.shape = EdgesJoined(Merged(built, sources));
            if (isSolid)
                piece.shape = Separated(piece.shape, call);
            piece.shape.Assemble();
            piece.shape.TakeSolidProps(sources);
            if (isSolid)
                RefuseOpenShell(piece.shape, call);
            RefuseUnchecked(piece.shape, call);
            out.push_back(std::move(piece));
        }
        return out;
    }

}
