// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/cornerdome.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>

#include "planex/brep/blendedpatch.hpp"
#include "planex/brep/plainkind.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/rollingball.hpp"

namespace planex2d {

    namespace {

        using Point = HomogeneousCurve::Point;

        Point Lifted(const Vector3 &p, double w) { return {p.x * w, p.y * w, p.z * w, w}; }
        Vector3 Moving(const Point &p) { return {p[0], p[1], p[2]}; }
        Vector3 Placed(const Point &p) { return Moving(p) * (1.0 / p[3]); }

        // the corner about the ball that touches the common face (normal n towards it) and both walls (normals w), its centre the origin; up: along the rounding towards
        // the common face. The walls in order: 0 the one whose contact line lies higher on the rounding
        class CornerFrame {
            public:
                double radius, inner;
                Vector3 n, up;
                std::array<Vector3, 2> w, across, along, round, edge;
                // the contact lines' heights along n, and along up where they meet the rounding's borders
                std::array<double, 2> h{}, height{};
                Vector3 toSlice;

                CornerFrame(double radius, double inner, const Vector3 &n, const Vector3 &up, const std::array<Vector3, 2> &w);
                // the slices parallel to the common face are this arc, grown by the ball's profile
                HomogeneousCurve SliceArc() const;
                // the slice at the profile's angle, and how it goes on down there: it grows, its height falls
                HomogeneousCurve SliceAt(double angle) const;
                HomogeneousCurve WayDown(double angle) const;
                double Turn() const { return Norm(Cross(w[0], w[1])); }
                double Step() const { return height[0] - height[1]; }
                HomogeneousCurve FootCurve(double from, double to, double slopeFrom, double slopeTo) const;
                // along the rounding's arc: how fast its point moves at either end
                double Speed() const { return std::sqrt(2.0 * (1.0 - Dot(w[0], w[1]))) * inner; }
                HomogeneousCurve FilletBorder(size_t side, const Vector3 &slice, double top) const;
                double RiseAlong(size_t side) const { return Dot(along[side], up) / Dot(along[side], round[side]); }
        };

        CornerFrame::CornerFrame(double radius, double inner, const Vector3 &n, const Vector3 &up, const std::array<Vector3, 2> &w) : radius(radius), inner(inner), n(n), up(up), w(w) {
            const Vector3 toAxis = (w[0] + w[1]) * ((radius - inner) / (1.0 + Dot(w[0], w[1])));
            for (size_t i = 0; i < 2; ++i) {
                h[i] = radius * Dot(w[i], n);
                across[i] = Normalized(w[i] - n * Dot(w[i], n));
                edge[i] = toAxis + w[i] * inner;
                height[i] = (h[i] - Dot(n, edge[i])) / Dot(n, up);
                // on from the first wall, on past the second
                round[i] = Normalized(i == 0 ? w[1] - w[0] * Dot(w[0], w[1]) : w[1] * Dot(w[0], w[1]) - w[0]);
            }
            for (size_t i = 0; i < 2; ++i) {
                const Vector3 d = Normalized(Cross(n, w[i]));
                along[i] = d * (Dot(d, across[1 - i]) * (i == 0 ? 1.0 : -1.0) > 0.0 ? 1.0 : -1.0);
            }
            toSlice = (across[0] + across[1]) * ((1.0 - inner / radius) / (1.0 + Dot(across[0], across[1])));
        }

        HomogeneousCurve CornerFrame::SliceArc() const {
            const HomogeneousCurve arc = HomogeneousCurve::UnitArc(across[0], across[1]);
            std::vector<Point> out;
            for (const Point &p : arc.Powers()) {
                const Vector3 x = Moving(p) * (inner / radius) + toSlice * p[3];
                out.push_back({x.x, x.y, x.z, p[3]});
            }
            return HomogeneousCurve(std::move(out));
        }

        HomogeneousCurve CornerFrame::SliceAt(double angle) const {
            const HomogeneousCurve arc = SliceArc();
            std::vector<Point> out;
            for (const Point &p : arc.Powers()) {
                const Vector3 x = Moving(p) * (radius * std::cos(angle)) + n * (radius * std::sin(angle) * p[3]);
                out.push_back({x.x, x.y, x.z, p[3]});
            }
            return HomogeneousCurve(std::move(out));
        }

        HomogeneousCurve CornerFrame::WayDown(double angle) const {
            const HomogeneousCurve arc = SliceArc();
            std::vector<Point> out;
            for (const Point &p : arc.Powers()) {
                const Vector3 x = Moving(p) * (radius * std::sin(angle)) - n * (radius * std::cos(angle) * p[3]);
                out.push_back({x.x, x.y, x.z, 0.0});
            }
            return HomogeneousCurve(std::move(out));
        }

        // the lower border on the rounding: its heights and how they grow per parameter at both ends
        HomogeneousCurve CornerFrame::FootCurve(double from, double to, double slopeFrom, double slopeTo) const {
            const HomogeneousCurve arc = HomogeneousCurve::UnitArc(w[0], w[1]);
            const Vector3 axis = edge[0] - w[0] * inner;
            std::vector<Point> out;
            for (const Point &p : arc.Powers()) {
                const Vector3 x = Moving(p) * inner + axis * p[3];
                out.push_back({x.x, x.y, x.z, p[3]});
            }
            const HomogeneousCurve slope = arc.Slope();
            return HomogeneousCurve(std::move(out)) + HomogeneousCurve::Hermite(from, slopeFrom + from * slope.At(0.0)[3], to, slopeTo + to * slope.At(1.0)[3], up);
        }

        // on a side's fillet, from the slice's end (over the sphere's centre, divided by the profile's own radius) at the profile's angle top down to the contact line's
        // height, where it ends upright: along the profile exact, along the fillet a cubic
        HomogeneousCurve CornerFrame::FilletBorder(size_t side, const Vector3 &slice, double top) const {
            const double low = std::asin(h[side] / radius), turn = top - low;
            const Vector3 &m = across[side], &g = along[side], start = m * std::cos(top) + n * std::sin(top), end = m * std::cos(low) + n * std::sin(low);
            const HomogeneousCurve arc = HomogeneousCurve::UnitArc(start, end), slope = arc.Slope();
            const double speed = 2.0 * std::sin(0.5 * turn), reach = Dot(slice, g);
            Vector3 down = Normalized(Cross(g, w[side]));
            if (Dot(down, up) > 0.0)
                down = down * -1.0;
            const double from = radius * std::cos(top) * reach, slopeFrom = radius * std::sin(top) * speed * reach;
            const double to = Dot(edge[side] + up * height[side], g), slopeTo = Dot(up, g) / Dot(up, down) * radius * speed;
            std::vector<Point> out;
            for (const Point &p : arc.Powers())
                out.push_back({p[0] * radius, p[1] * radius, p[2] * radius, p[3]});
            return HomogeneousCurve(std::move(out)) + HomogeneousCurve::Hermite(from, slopeFrom + from * slope.At(0.0)[3], to, slopeTo + to * slope.At(1.0)[3], g);
        }

        // x = a[0] b[0] + a[1] b[1] + a[2] b[2], x and b homogeneous: the smallest squares, x lying among them by construction
        std::array<double, 3> Among(const Point &x, const std::array<Point, 3> &b, size_t count) {
            const auto dot = [](const Point &p, const Point &q) { return p[0] * q[0] + p[1] * q[1] + p[2] * q[2] + p[3] * q[3]; };
            // Gram and Schmidt, twice over
            std::array<Point, 3> q{};
            std::array<std::array<double, 3>, 3> r{};
            for (size_t k = 0; k < count; ++k) {
                q[k] = b[k];
                for (int again = 0; again < 2; ++again)
                    for (size_t i = 0; i < k; ++i) {
                        const double f = dot(q[i], q[k]);
                        r[i][k] += f;
                        for (size_t c = 0; c < 4; ++c)
                            q[k][c] -= f * q[i][c];
                    }
                r[k][k] = std::sqrt(dot(q[k], q[k]));
                for (double &c : q[k])
                    c /= r[k][k];
            }
            std::array<double, 3> a{};
            for (size_t k = count; k-- > 0;) {
                a[k] = dot(q[k], x);
                for (size_t i = k + 1; i < count; ++i)
                    a[k] -= r[k][i] * a[i];
                a[k] /= r[k][k];
            }
            return a;
        }

        // the derivative across a border: at each of its points in the plane of the neighbour's direction there, the border's own and the point; its two end values
        // given (the sides' own derivatives), between them each share linear. At a pole the border does not move
        HomogeneousCurve AcrossAlong(const HomogeneousCurve &border, const HomogeneousCurve &direction, const Point &from, const Point &to, bool isPole) {
            const HomogeneousCurve slope = border.Slope();
            std::array<std::array<double, 3>, 2> ends;
            for (size_t i = 0; i < 2; ++i) {
                const double t = (double)i;
                ends[i] = isPole ? Among(i == 0 ? from : to, {direction.At(t), border.At(t), Point{}}, 2) : Among(i == 0 ? from : to, {direction.At(t), border.At(t), slope.At(t)}, 3);
            }
            const auto share = [&](size_t k) { return std::vector<double>{ends[0][k], ends[1][k] - ends[0][k]}; };
            const HomogeneousCurve out = direction * share(0) + border * share(1);
            return isPole ? out : out + slope * share(2);
        }

        // the derivative across a border on a fillet: in the plane of the fillet's own direction g, the border's and the point; values and derivatives given at both ends
        HomogeneousCurve AcrossFillet(const HomogeneousCurve &border, const Vector3 &g, const std::array<Point, 2> &value, const std::array<Point, 2> &derivative) {
            const HomogeneousCurve slope = border.Slope(), second = slope.Slope();
            const Point along{g.x, g.y, g.z, 0.0};
            std::array<std::array<double, 3>, 2> v{}, d{};
            for (size_t i = 0; i < 2; ++i) {
                const double t = (double)i;
                const std::array<Point, 3> basis{along, border.At(t), slope.At(t)};
                v[i] = Among(value[i], basis, 3);
                Point rest = derivative[i];
                for (size_t c = 0; c < 4; ++c)
                    rest[c] -= v[i][1] * slope.At(t)[c] + v[i][2] * second.At(t)[c];
                d[i] = Among(rest, basis, 3);
            }
            const auto share = [&](size_t k) {
                std::vector<double> out;
                for (const Point &p : HomogeneousCurve::Hermite(v[0][k], d[0][k], v[1][k], d[1][k], {1.0, 0.0, 0.0}).Powers())
                    out.push_back(p[0]);
                return out;
            };
            return HomogeneousCurve({along}) * share(0) + border * share(1) + slope * share(2);
        }

        // the patch between a border above it and the rounding; left: its border on the first fillet, or on the first wall
        BSplineMap PatchOver(const CornerFrame &f, const PatchBorder &over, bool isPole, const HomogeneousCurve &lower, const HomogeneousCurve &left, bool isOnWall, const HomogeneousCurve &right,
                             const Vector3 &centre) {
            const HomogeneousCurve leftSlope = left.Slope(), rightSlope = right.Slope();
            const HomogeneousCurve downUpper = AcrossAlong(over.curve, over.across, leftSlope.At(0.0), rightSlope.At(0.0), isPole);
            const HomogeneousCurve downLower = AcrossAlong(lower, lower.WeightedAlong(f.up * -1.0), leftSlope.At(1.0), rightSlope.At(1.0), false);
            const HomogeneousCurve upperSlope = over.curve.Slope(), lowerSlope = lower.Slope(), upperTwist = downUpper.Slope(), lowerTwist = downLower.Slope();
            const auto across = [&](const HomogeneousCurve &side, size_t i, bool isPlane) {
                const double u = (double)i;
                const std::array<Point, 2> value{upperSlope.At(u), lowerSlope.At(u)}, derivative{upperTwist.At(u), lowerTwist.At(u)};
                return isPlane ? HomogeneousCurve::Hermite(value[0], derivative[0], value[1], derivative[1]) : AcrossFillet(side, f.along[i], value, derivative);
            };
            return BlendedPatch({over.curve, downUpper}, {lower, downLower}, {left, across(left, 0, isOnWall)}, {right, across(right, 1, false)}, centre);
        }

        // the dome of a fillet's corner: its slices parallel to the common face from the tip down to the one at the profile's angle low
        BSplineMap DomeOf(const CornerFrame &f, double low, const Vector3 &centre) {
            const double turn = 0.5 * std::numbers::pi - low, half = std::cos(0.5 * turn);
            const std::array<double, 3> up{1.0, 1.0, std::sin(low)}, out{0.0, std::tan(0.5 * turn), std::cos(low)}, weight{1.0, half, 1.0};
            const double c = f.inner / f.radius, across = std::sqrt(0.5 * (1.0 + Dot(f.across[0], f.across[1])));
            const std::array<Vector3, 3> slice{f.toSlice + f.across[0] * c, (f.across[0] + f.across[1]) * (1.0 / (1.0 + Dot(f.across[0], f.across[1]))), f.toSlice + f.across[1] * c};
            const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j) {
                    poles.push_back(centre + f.n * (f.radius * up[j]) + slice[i] * (f.radius * out[j]));
                    weights.push_back((i == 1 ? across : 1.0) * weight[j]);
                }
            return BSplineMap(2, 2, knots, knots, std::move(poles), std::move(weights), false, false);
        }

    }

    namespace {

        // the plane or cylinder a face lies on, a B-spline face's that is exactly one too
        std::optional<PlainKind> FlatOrRound(const Face3d &f) {
            if (std::holds_alternative<PlaneMap>(f.Map()) || std::holds_alternative<CylinderMap>(f.Map()))
                return PlainKind{f.Map(), false};
            return PlainKindOf(f.Map());
        }

        bool IsFlat(const Face3d &f) {
            const std::optional<PlainKind> kind = FlatOrRound(f);
            return kind && std::holds_alternative<PlaneMap>(kind->map);
        }

    }

    // the arc left on the plane shrinks with the rounding's radius: one whose ends lie within two fits of each other is no edge (two lines drawn that near are one)
    bool IsDomed(const Shape3d &s, uint32_t edge, const std::array<double, 2> &lengths) {
        const Edge3d &e = s.Edges()[edge];
        if (e.start == e.end || e.faces.size() != 2 || e.faces[0] == e.faces[1])
            return false;
        const ssi::EdgeSide side = ssi::SideOfEdge(s, edge);
        for (size_t i = 0; i < 2; ++i) {
            const std::optional<PlainKind> round = FlatOrRound(s.Faces()[e.faces[1 - i]]);
            const CylinderMap *c = round ? std::get_if<CylinderMap>(&round->map) : nullptr;
            if (!c || !IsFlat(s.Faces()[e.faces[i]]))
                continue;
            // the ball beside the rounding on the side of its axis
            const bool isTowardsAxis = (i == 0 ? side.isReversedB : side.isReversedA) != round->isTurned ? !side.isOuter : side.isOuter;
            const double chord = Norm(s.Vertices()[e.end].point - s.Vertices()[e.start].point);
            return isTowardsAxis && chord * (c->radius - lengths[i]) <= 2.0 * ssi::fitTolerance * c->radius;
        }
        return false;
    }

    namespace {

        FreeSpline3d InSpace(const HomogeneousCurve &curve, const Vector3 &centre) { return FreeSpline3d{curve.ToCurve(centre)}; }

        // the corners of a patch's (u, v): at U 0 and 1 for V 0, then for V 1
        std::array<Vertex, 4> CornersOf(const BSplineMap &map) {
            return {Vertex{0.0, 0.0}, Vertex{map.uScale, 0.0}, Vertex{0.0, map.vScale}, Vertex{map.uScale, map.vScale}};
        }

        // the corner's planes seen from the ball, so that a pocket's corner is the same corner: n towards the common face, w towards each wall
        class CornerMaker {
            private:
                CornerDome dome;
                std::array<uint32_t, 2> walls;
                std::array<Vector3, 2> top, w;
                Vector3 n, up;
                double inner = 0.0;
                bool isSquare = false;

                Curve3d Foot(const HomogeneousCurve &curve, const Vector3 &centre, const Vector3 &from, const Vector3 &to) const;
                CornerDome OnePatch(const CornerFrame &f, const Vector3 &centre, const std::array<size_t, 2> &of);
                CornerDome Stepped(const CornerFrame &f, const Vector3 &centre, const std::array<size_t, 2> &of);

            public:
                CornerMaker(const Shape3d &s, uint32_t arc, const std::array<uint32_t, 2> &walls, double inset, double depth);
                CornerDome Filleted(double r);
                CornerDome Chamfered(double inset, double depth);
        };

        CornerMaker::CornerMaker(const Shape3d &s, uint32_t arc, const std::array<uint32_t, 2> &walls, double inset, double depth) : walls(walls) {
            const Edge3d &e = s.Edges()[arc];
            top = {s.Vertices()[e.start].point, s.Vertices()[e.end].point};
            const bool isFirst = IsFlat(s.Faces()[e.faces[0]]);
            dome.arc = arc;
            dome.common = e.faces[isFirst ? 0 : 1];
            dome.rounding = e.faces[isFirst ? 1 : 0];
            dome.vertices = {e.start, e.end};
            const PlainKind support = *FlatOrRound(s.Faces()[dome.rounding]);
            const CylinderMap &round = std::get<CylinderMap>(support.map);
            inner = round.radius;
            const std::string where = "Fillet: size " + NumberText(inset) + " is not below the radius " + NumberText(inner) + " of the rounding that edge " + s.EdgeText(arc) + " runs over";
            const double out = ssi::SideOfEdge(s, arc).isOuter ? 1.0 : -1.0;
            const auto towards = [&](uint32_t f, const Vector3 &p) {
                const Face3d &face = s.Faces()[f];
                return Normalized(face.NormalAt(face.UVOf(p))) * (s.IsTurned(f) ? -out : out);
            };
            for (const uint32_t f : walls)
                if (!IsFlat(s.Faces()[f]))
                    throw std::invalid_argument(where + ", and a wall beside it is not plane: not built yet");
            n = towards(dome.common, top[0]);
            up = Normalized(round.frame.Normal()) * (Dot(round.frame.Normal(), n) > 0.0 ? 1.0 : -1.0);
            w = {towards(walls[0], top[0]), towards(walls[1], top[1])};
            const double within = ssi::PointRounding(Norm(top[0]) + depth);
            if (!((1.0 + Dot(w[0], w[1])) * depth > within) || !(Dot(e.PointAtFraction(0.5) - (top[0] - w[0] * inner), w[0] + w[1]) > 0.0))
                throw std::invalid_argument(where + ", and the walls beside it do not meet at a corner past it: not built yet");
            isSquare = Norm(n - up) * depth <= within;
        }

        // a level border is a circle's arc
        Curve3d CornerMaker::Foot(const HomogeneousCurve &curve, const Vector3 &centre, const Vector3 &from, const Vector3 &to) const {
            if (!isSquare)
                return InSpace(curve, centre);
            const Vector3 axis = top[0] - w[0] * inner;
            const PlaneMap level{AxisSystem(axis + n * Dot(from - axis, n), n, w[0])};
            const Vertex a = level.ToUV(from), b = level.ToUV(to);
            return Arc3d{level, Arc(a, b, Vertex{}, Cross(a, b) > 0.0)};
        }

        // a cone from the tip over the lower border on the rounding, which leaves along both chamfers' own lower borders: so it touches both, wherever the common face leans
        CornerDome CornerMaker::Chamfered(double inset, double depth) {
            // the frame of a ball of the rounding's own radius: only its walls, its rounding and the directions are asked
            const CornerFrame f(inner, inner, n, up, w);
            const Vector3 centre = top[0] - w[0] * inner;
            std::array<Vector3, 2> foot;
            for (size_t i = 0; i < 2; ++i)
                // the length lies on the wall square to its edge with the common face
                foot[i] = top[i] + up * (depth / Dot(Normalized(w[i] * Dot(n, w[i]) - n), up));
            const HomogeneousCurve lower = f.FootCurve(Dot(foot[0] - centre, up), Dot(foot[1] - centre, up), f.RiseAlong(0) * f.Speed(), f.RiseAlong(1) * f.Speed());
            // where the two borders on the common face cross, each inset from its edge
            const std::array<Vector3, 2> &m = f.across;
            const double a = Dot(m[0], top[0] - centre) - inset, b = Dot(m[1], top[1] - centre) - inset, c = Dot(m[0], m[1]);
            const Vector3 tip = (m[0] * (a - b * c) + m[1] * (b - a * c)) * (1.0 / (1.0 - c * c)) + n * Dot(n, top[0] - centre);
            const HomogeneousCurve upper = lower.Weighted(tip), down = lower + upper * std::vector<double>{-1.0}, lowerSlope = lower.Slope(), upperSlope = upper.Slope(), turn = down.Slope();
            const auto side = [&](double t) { return PatchBorder{HomogeneousCurve({upper.At(t), down.At(t)}), HomogeneousCurve({upperSlope.At(t), turn.At(t)})}; };
            const std::array<PatchBorder, 2> sides{side(0.0), side(1.0)};
            BSplineMap map = BlendedPatch({upper, down}, {lower, down}, sides[0], sides[1], centre);
            const std::array<Vertex, 4> at = CornersOf(map);
            dome.points = {centre + tip, foot[0], foot[1]};
            for (size_t i = 0; i < 2; ++i)
                dome.borders.push_back({0, i + 1, InSpace(sides[i].curve, centre), i, std::nullopt});
            dome.borders.push_back({1, 2, Foot(lower, centre, foot[0], foot[1]), std::nullopt, dome.rounding});
            dome.patches.push_back({std::move(map), {{0, at[0], at[2]}, {1, at[1], at[3]}, {2, at[2], at[3]}}, true});
            return std::move(dome);
        }

        // the step: where the common face leans the two contact lines end at two heights beside the rounding. The plain dome's foot would leave them at 90 -+ atan(step /
        // (inner sin(turn))) degrees: up to 30, where an equilateral triangle still fits the corner, one patch; beyond that the step, so that a mesh meets no sharp corner
        // and no short edge
        CornerDome CornerMaker::Filleted(double r) {
            // the ball's centre, r from the three planes
            const std::array<double, 3> at{Dot(n, top[0]) - r, Dot(w[0], top[0]) - r, Dot(w[1], top[1]) - r};
            const Vector3 centre = (Cross(w[0], w[1]) * at[0] + Cross(w[1], n) * at[1] + Cross(n, w[0]) * at[2]) * (1.0 / Dot(n, Cross(w[0], w[1])));
            const size_t higher = Dot(w[1], n) > Dot(w[0], n) ? 1 : 0;
            const CornerFrame f(r, inner, n, up, {w[higher], w[1 - higher]});
            dome.points.assign(3, centre + n * r);
            return f.Step() > inner * f.Turn() * std::numbers::inv_sqrt3 ? Stepped(f, centre, {higher, 1 - higher}) : OnePatch(f, centre, {higher, 1 - higher});
        }

        // from the tip to the rounding, the foot along both contact lines; square to the walls the exact dome
        CornerDome CornerMaker::OnePatch(const CornerFrame &f, const Vector3 &centre, const std::array<size_t, 2> &of) {
            const double angle = 0.5 * std::numbers::pi;
            const HomogeneousCurve slice = f.SliceArc();
            const HomogeneousCurve lower = f.FootCurve(f.height[0], f.height[1], f.RiseAlong(0) * f.Speed(), f.RiseAlong(1) * f.Speed());
            const std::array<HomogeneousCurve, 2> sides{f.FilletBorder(0, Placed(slice.At(0.0)), angle), f.FilletBorder(1, Placed(slice.At(1.0)), angle)};
            for (size_t i = 0; i < 2; ++i) {
                dome.points[1 + of[i]] = centre + f.edge[i] + f.up * f.height[i];
                dome.borders.push_back({0, 1 + of[i], InSpace(sides[i], centre), of[i], std::nullopt});
            }
            const size_t high = 1 + of[0], low = 1 + of[1];
            dome.borders.push_back({high, low, Foot(lower, centre, dome.points[high], dome.points[low]), std::nullopt, dome.rounding});
            BSplineMap map = isSquare ? DomeOf(f, 0.0, centre) : PatchOver(f, {slice.Weighted(f.n * f.radius), f.WayDown(angle)}, true, lower, sides[0], false, sides[1], centre);
            const std::array<Vertex, 4> at = CornersOf(map);
            dome.patches.push_back({std::move(map), {{0, at[0], at[2]}, {1, at[1], at[3]}, {2, at[2], at[3]}}, true});
            return std::move(dome);
        }

        // the exact dome down to the slice through the higher contact line, below it a patch of four sides: the slice, the step on the higher wall, which begins along the
        // dome's border and ends upright, the lower fillet's border and the foot, level at the step and along the lower contact line at its other end
        CornerDome CornerMaker::Stepped(const CornerFrame &f, const Vector3 &centre, const std::array<size_t, 2> &of) {
            const double angle = std::asin(f.h[0] / f.radius);
            const HomogeneousCurve upper = f.SliceAt(angle), way = f.WayDown(angle), lower = f.FootCurve(f.height[1], f.height[1], 0.0, f.RiseAlong(1) * f.Speed());
            const Vector3 start = Placed(upper.At(0.0)), leaving = Moving(way.At(0.0)), end = f.edge[0] + f.up * f.height[1];
            const double drop = Dot(start - end, f.up);
            // no more than twice its way across at the start (a parabola): from three times on the step would run over the rounding's border before it ends on it
            const double across = Dot(leaving, f.round[0]) * (drop / -Dot(leaving, f.up)), most = 2.0 * Dot(end - start, f.round[0]);
            const Vector3 first = leaving * (drop / -Dot(leaving, f.up) * (across > most ? most / across : 1.0)), last = f.up * -drop;
            const HomogeneousCurve step = HomogeneousCurve::Hermite(Lifted(start, 1.0), {first.x, first.y, first.z, 0.0}, Lifted(end, 1.0), {last.x, last.y, last.z, 0.0});
            const HomogeneousCurve side = f.FilletBorder(1, Placed(f.SliceArc().At(1.0)), angle);
            BSplineMap cap = DomeOf(f, angle, centre), below = PatchOver(f, {upper, way}, false, lower, step, true, side, centre);
            const std::array<Vertex, 4> above = CornersOf(cap), at = CornersOf(below);
            const auto profile = [&](size_t i) {
                Curve<double, Vector3> c;
                c.degree = 2;
                c.knots = cap.vKnots;
                c.poles.assign(cap.poles.begin() + (std::ptrdiff_t)(3 * i), cap.poles.begin() + (std::ptrdiff_t)(3 * i + 3));
                c.weights.assign(cap.weights.begin() + (std::ptrdiff_t)(3 * i), cap.weights.begin() + (std::ptrdiff_t)(3 * i + 3));
                return FreeSpline3d{std::move(c)};
            };
            const size_t high = 1 + of[0], low = 1 + of[1];
            dome.points[high] = centre + start;
            dome.points[low] = centre + f.edge[1] + f.up * f.height[1];
            dome.points.push_back(centre + Placed(upper.At(1.0)));
            dome.points.push_back(centre + end);
            dome.points.push_back(centre + f.edge[0] + f.up * f.height[0]);
            dome.borders.push_back({0, high, profile(0), of[0], std::nullopt});
            dome.borders.push_back({0, 3, profile(2), of[1], std::nullopt});
            dome.borders.push_back({high, 3, InSpace(upper, centre), std::nullopt, std::nullopt});
            dome.borders.push_back({high, 4, InSpace(step, centre), std::nullopt, std::nullopt, 6});
            dome.borders.push_back({3, low, InSpace(side, centre), of[1], std::nullopt});
            dome.borders.push_back({4, low, InSpace(lower, centre), std::nullopt, dome.rounding});
            // the contact line run on to the rounding's edge
            const Vector3 &out = dome.points[5], onward = out - dome.points[high];
            const PlaneMap wall{AxisSystem(dome.points[high], f.w[0], onward)};
            dome.borders.push_back({high, 5, Line3d{wall, Line(wall.ToUV(dome.points[high]), wall.ToUV(out))}, std::nullopt, walls[of[0]]});
            dome.patches.push_back({std::move(cap), {{0, above[0], above[2]}, {1, above[1], above[3]}, {2, above[2], above[3]}}, true});
            dome.patches.push_back({std::move(below), {{2, at[0], at[1]}, {3, at[0], at[2]}, {4, at[1], at[3]}, {5, at[2], at[3]}}, false});
            return std::move(dome);
        }

    }

    CornerDome CornerDomeOf(const Shape3d &s, uint32_t arc, const std::array<uint32_t, 2> &walls, double inset, double depth, bool isChamfer) {
        CornerMaker corner(s, arc, walls, inset, depth);
        return isChamfer ? corner.Chamfered(inset, depth) : corner.Filleted(inset);
    }

}
