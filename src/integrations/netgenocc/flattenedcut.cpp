// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/flattenedcut.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <utility>

#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepTools.hxx>
#include <Bnd_Box.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <ElSLib.hxx>
#include <Precision.hxx>
#include <gp.hxx>
#include <gp_Ax2.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>

#include "planex/core/timer.hpp"
#include "planex/integrations/netgenocc/chebyshev.hpp"
#include "planex/integrations/netgenocc/onesurface.hpp"

namespace planex2d {

    namespace {

        constexpr size_t none = (size_t)-1;
        // halvings of a bracket: below a double's resolution of it
        constexpr int halvings = 60;
        constexpr double golden = 0.6180339887498949;
        // golden-section steps: the bracket shrinks by golden^80, below a double's resolution of it
        constexpr int narrowings = 80;

        struct Placed {
            gp_Ax3 frame;
            double r1, r2;
        };

        double Nearest(double x, double to, double period) {
            return period > 0.0 ? x + period * std::round((to - x) / period) : x;
        }

        std::optional<Placed> PlacedOf(const BRepAdaptor_Surface &s) {
            switch (s.GetType()) {
                case GeomAbs_Plane:
                    return Placed{s.Plane().Position(), 0.0, 0.0};
                case GeomAbs_Cylinder:
                    return Placed{s.Cylinder().Position(), s.Cylinder().Radius(), 0.0};
                case GeomAbs_Cone:
                    return Placed{s.Cone().Position(), s.Cone().RefRadius(), s.Cone().SemiAngle()};
                case GeomAbs_Sphere:
                    return Placed{s.Sphere().Position(), s.Sphere().Radius(), 0.0};
                case GeomAbs_Torus:
                    return Placed{s.Torus().Position(), s.Torus().MajorRadius(), s.Torus().MinorRadius()};
                default:
                    return std::nullopt;
            }
        }

        bool IsQuadric(GeomAbs_SurfaceType t) {
            return t == GeomAbs_Plane || t == GeomAbs_Cylinder || t == GeomAbs_Cone || t == GeomAbs_Sphere;
        }

        // a cylinder or cone flattened before a plane (where its rulings cross the plane steeply), a plane before a sphere, a
        // sphere before a torus: a ruled face's cut is a quadratic in v (against a torus a quartic), a circle about a
        // cylinder's or cone's axis one v; a sphere's along its meridians a polynomial in tan(v / 2); a torus
        // flattened only against a torus
        int Rank(GeomAbs_SurfaceType t) {
            return t == GeomAbs_Cylinder || t == GeomAbs_Cone ? 3 : t == GeomAbs_Plane ? 2 : t == GeomAbs_Sphere ? 1 : 0;
        }

        // the sine of the shallowest angle between the plane and a ruling of the cylinder or cone (below 0: a ruling parallel
        // to the plane)
        double ShallowestRuling(const gp_Pln &p, const BRepAdaptor_Surface &ruled) {
            const gp_XYZ n = p.Axis().Direction().XYZ();
            if (ruled.GetType() == GeomAbs_Cylinder)
                return std::abs(n.Dot(ruled.Cylinder().Axis().Direction().XYZ()));
            const gp_XYZ a = ruled.Cone().Axis().Direction().XYZ();
            const double alpha = std::abs(ruled.Cone().SemiAngle());
            return std::cos(alpha) * std::abs(n.Dot(a)) - std::sin(alpha) * n.Crossed(a).Modulus();
        }

        // on the other's surface within OCC's precision, as every point of the model
        bool IsApexOn(const BRepAdaptor_Surface &cone, const BRepAdaptor_Surface &other) {
            if (cone.GetType() != GeomAbs_Cone)
                return false;
            const gp_Pnt apex = cone.Cone().Apex();
            const gp_Pnt2d uv = FootOn(other, apex);
            return other.Value(uv.X(), uv.Y()).Distance(apex) <= Precision::Confusion();
        }

        // a cone whose apex lies on the other surface never: flattened, its whole apex row would lie on the cut, while on the
        // other face flattened the apex is a point of the cut where the normals are parallel (the cone's equation has no
        // gradient there), a fork or a touch. Two cones each with its apex on the other (nearly coincident ones, which the
        // difference form takes: fuzz seeds 45, 52, 80) and all else by rank; between a plane and a cylinder or cone the ruled
        // face only where every ruling crosses the plane at 45 degrees or more: rulings nearly along the plane run along the
        // cut (fuzz seeds 2008, 2009: none taken), and from 45 degrees on either frame serves
        bool IsFlattenedBefore(const BRepAdaptor_Surface &x, const BRepAdaptor_Surface &y) {
            if (const bool isApexOfYOnX = IsApexOn(y, x); isApexOfYOnX != IsApexOn(x, y))
                return isApexOfYOnX;
            const GeomAbs_SurfaceType tx = x.GetType(), ty = y.GetType();
            const auto isRuled = [](GeomAbs_SurfaceType t) { return t == GeomAbs_Cylinder || t == GeomAbs_Cone; };
            if (tx == GeomAbs_Plane && isRuled(ty))
                return ShallowestRuling(x.Plane(), y) < std::sqrt(0.5);
            if (isRuled(tx) && ty == GeomAbs_Plane)
                return ShallowestRuling(y.Plane(), x) >= std::sqrt(0.5);
            return Rank(tx) > Rank(ty) && (IsQuadric(ty) || ty == GeomAbs_Torus);
        }

        // where every u is the point: a sphere's poles, a cone's apex; within OCC's precision, as every point of the model
        bool IsWhereAnyU(const BRepAdaptor_Surface &s, const gp_Pnt &x) {
            if (s.GetType() == GeomAbs_Cone)
                return x.Distance(s.Cone().Apex()) <= Precision::Confusion();
            if (s.GetType() != GeomAbs_Sphere)
                return false;
            const gp_XYZ c = s.Sphere().Location().XYZ(), z = s.Sphere().Position().Direction().XYZ() * s.Sphere().Radius();
            return (x.XYZ() - c - z).Modulus() <= Precision::Confusion() || (x.XYZ() - c + z).Modulus() <= Precision::Confusion();
        }

        // a sphere is flattened against a cone only with the cone's apex on it: turned so that the apex lies on its equator
        // half a turn from its seam, in the middle of the lines' range and away from the poles (fuzz class "cone at the pole":
        // at the sphere's own pole the apex row would again lie on the cut)
        gp_Ax3 ApexFrame(const gp_Sphere &s, const gp_Pnt &apex) {
            const gp_Dir x(s.Location().XYZ() - apex.XYZ());
            return gp_Ax3(s.Location(), gp_Ax2(s.Location(), x).XDirection(), x);
        }

        // the way a plane's cut runs: along the other plane, or along a cylinder's or cone's axis seen in the plane; none
        // where it runs no one way (a sphere's or torus's cut, the axis across the plane)
        std::optional<gp_Dir> CutDirection(const gp_Pln &p, const BRepAdaptor_Surface &other) {
            const gp_XYZ n = p.Axis().Direction().XYZ();
            gp_XYZ d;
            switch (other.GetType()) {
                case GeomAbs_Plane:
                    d = n.Crossed(other.Plane().Axis().Direction().XYZ());
                    break;
                case GeomAbs_Cylinder:
                    d = other.Cylinder().Axis().Direction().XYZ();
                    break;
                case GeomAbs_Cone:
                    d = other.Cone().Axis().Direction().XYZ();
                    break;
                default:
                    return std::nullopt;
            }
            d -= n * n.Dot(d);
            return d.Modulus() > gp::Resolution() ? std::optional<gp_Dir>(d) : std::nullopt;
        }

        template <class F>
        double Bisected(const F &f, double lo, double hi) {
            const bool isLoAbove = f(lo) >= 0.0;
            for (int k = 0; k < halvings; ++k) {
                const double mid = 0.5 * (lo + hi);
                ((f(mid) >= 0.0) == isLoAbove ? lo : hi) = mid;
            }
            return 0.5 * (lo + hi);
        }

        // sign 1 a maximum, -1 a minimum
        template <class F>
        double Extremum(const F &f, double lo, double hi, double sign) {
            double a = hi - golden * (hi - lo), b = lo + golden * (hi - lo);
            double fa = sign * f(a), fb = sign * f(b);
            for (int k = 0; k < narrowings; ++k)
                if (fa < fb) {
                    lo = a;
                    a = b;
                    fa = fb;
                    b = lo + golden * (hi - lo);
                    fb = sign * f(b);
                } else {
                    hi = b;
                    b = a;
                    fb = fa;
                    a = hi - golden * (hi - lo);
                    fa = sign * f(a);
                }
            return 0.5 * (lo + hi);
        }

        struct Zeros {
            std::vector<double> simple, doubled, touching;
        };

        // a sample within near of 0 is 0, whichever sign rounding gave it: a change of sign counts between two samples
        // beyond it, and samples at 0 between two of one sign are a double zero (a minimum) or a touch (a maximum). (A
        // cylinder touching a box's face along the ruling its first and last samples lie on: three rulings within 1e-8
        // rad came out as cuts, fuzz seed 98.) A sampled extremum beyond near hides two zeros where its refined value
        // lies across 0 (a thin strip of overlap); within near of 0 it is a double zero or a touch as well
        template <class F, class N>
        Zeros ZerosOf(const F &f, const N &near, const std::vector<double> &u) {
            std::vector<double> y(u.size());
            std::vector<bool> isZero(u.size());
            for (size_t k = 0; k < u.size(); ++k) {
                y[k] = f(u[k]);
                isZero[k] = std::abs(y[k]) <= near(u[k]);
            }
            Zeros out;
            size_t before = none;
            for (size_t k = 0; k < u.size(); ++k) {
                if (isZero[k])
                    continue;
                if (before != none && (y[before] >= 0.0) != (y[k] >= 0.0))
                    out.simple.push_back(Bisected(f, u[before], u[k]));
                else if (before != none && k > before + 1)
                    (y[k] < 0.0 ? out.touching : out.doubled).push_back(Extremum(f, u[before], u[k], y[k] < 0.0 ? 1.0 : -1.0));
                before = k;
            }
            for (size_t k = 1; k + 1 < u.size(); ++k) {
                const bool isMax = y[k] >= y[k - 1] && y[k] >= y[k + 1], isMin = y[k] <= y[k - 1] && y[k] <= y[k + 1];
                if (isZero[k - 1] || isZero[k] || isZero[k + 1] || isMax == isMin || (y[k] >= 0.0) == isMax)
                    continue;
                const double m = Extremum(f, u[k - 1], u[k + 1], isMax ? 1.0 : -1.0), at = f(m);
                if (std::abs(at) <= near(m))
                    (isMax ? out.touching : out.doubled).push_back(m);
                else if ((at >= 0.0) != (y[k] >= 0.0)) {
                    out.simple.push_back(Bisected(f, u[k - 1], m));
                    out.simple.push_back(Bisected(f, m, u[k + 1]));
                }
            }
            return out;
        }

        // the line through the last two points (a steep branch next to a shallow one keeps to itself)
        double Predicted(const gp_Pnt2d &before, const gp_Pnt2d &last, double t) {
            return last.X() == before.X() ? last.Y() : last.Y() + (last.Y() - before.Y()) * (t - last.X()) / (last.X() - before.X());
        }

        double FromChord(const gp_XYZ &x, const gp_XYZ &a, const gp_XYZ &b) {
            const gp_XYZ d = b - a;
            const double t = d.SquareModulus() > 0.0 ? std::clamp((x - a).Dot(d) / d.SquareModulus(), 0.0, 1.0) : 0.0;
            return (a + d * t - x).Modulus();
        }

        double NearestRoot(const Quadratic &q, double v) {
            const std::array<double, 2> r = q.Roots();
            const double d0 = std::abs(r[0] - v), d1 = std::abs(r[1] - v);
            return d1 < d0 || std::isnan(d0) ? r[1] : r[0];
        }

        // isNode: a meeting where the branches cross (the discriminant touches 0), not one where they turn back. turn: a
        // whole turn where the boundary closes a face that goes round, the first one again: it lies at u + turn, and what is
        // computed there is computed at u, so that it comes out as at the first, bit for bit
        struct Boundary {
            double u = 0.0;
            bool isMeet = false, isBottom = false, isTop = false, isNode = false;
            double turn = 0.0;
        };

        // between the u where the two branches meet (the discriminant's zeros) or one leaves the v range, each branch in the
        // range is a graph v(u)
        template <class Along, class Node, class Placed>
        class RuledTracer {
            private:
                const Along &along;
                const Node &node;
                const Placed &isPlaced;
                double u0, u1, v0, v1;
                bool isPeriodic;
                size_t n;

                double Tolerance(double u) const { return 1e-12 * (1.0 + std::abs(u)); }
                // one sample beyond either end: an extremum there is seen
                std::vector<double> Samples() const {
                    const double h = (u1 - u0) / (double)n;
                    std::vector<double> u(n + 3);
                    for (size_t k = 0; k < u.size(); ++k)
                        u[k] = u0 + h * ((double)k - 1.0);
                    return u;
                }
                void Add(std::vector<Boundary> &to, double u, Boundary flags) const {
                    if (isPeriodic)
                        u -= 2.0 * std::numbers::pi * std::floor((u - u0) / (2.0 * std::numbers::pi));
                    else if (u < u0 - Tolerance(u0) || u > u1 + Tolerance(u1))
                        return;
                    flags.u = u;
                    to.push_back(flags);
                }
                void AddEdgeCrossings(std::vector<Boundary> &to, const std::vector<double> &u, double v) const {
                    const auto at = [&](double x) { return along(x).At(v); };
                    // a tangent touch of the edge (a cap's plane on a cylinder) is a double zero within the coefficients'
                    // rounding, which the terms themselves, cancelling there, do not show
                    const auto rounding = [&](double x) { return along(x).AtRounding(v); };
                    for (double x : ZerosOf(at, rounding, u).simple)
                        Add(to, x, {0.0, false, v == v0, v == v1});
                }
                std::vector<Boundary> Merged(std::vector<Boundary> all) const {
                    std::sort(all.begin(), all.end(), [](const Boundary &a, const Boundary &b) { return a.u < b.u; });
                    std::vector<Boundary> out;
                    for (const Boundary &b : all)
                        if (!out.empty() && b.u - out.back().u <= Tolerance(b.u)) {
                            out.back().isMeet |= b.isMeet;
                            out.back().isBottom |= b.isBottom;
                            out.back().isTop |= b.isTop;
                            out.back().isNode |= b.isNode;
                        } else
                            out.push_back(b);
                    return out;
                }
                // a crossing of both ends at one u where the quadratic vanishes in between: a whole ruling (parallel axes). It
                // vanishes there to the zeros' bisection, 1e-6 of its change over one sample is far above that
                bool IsRuling(const Boundary &b) const {
                    const double v = 0.5 * (v0 + v1), h = (u1 - u0) / (double)n;
                    return b.isBottom && b.isTop && std::abs(along(b.u).At(v)) <= 1e-6 * std::abs(along(b.u + h).At(v));
                }
                double Snapped(const Boundary &at, double v) const {
                    const Quadratic q = along(at.u);
                    if (at.isNode)
                        if (const double crossing = node(at.u); std::isfinite(crossing))
                            return crossing;
                    if (at.isMeet && std::isfinite(-0.5 * q.b / q.a))
                        return -0.5 * q.b / q.a;
                    const std::array<double, 2> r = q.Roots();
                    const double other = v == r[0] ? r[1] : r[0];
                    if (at.isBottom && !(std::abs(other - v0) < std::abs(v - v0)))
                        return v0;
                    if (at.isTop && !(std::abs(other - v1) < std::abs(v - v1)))
                        return v1;
                    return v;
                }
                // from the middle outwards, each point the root nearest the line through the two before; the samples crowd at
                // the ends, where a branch meeting the other turns like a square root
                std::vector<gp_Pnt2d> Branch(const Boundary &a, const Boundary &b, double root) const {
                    const double end = b.u + b.turn;
                    const size_t m = std::max<size_t>(8, (size_t)std::ceil(0.5 * (double)n * (end - a.u) / (u1 - u0)));
                    const auto t = [&](size_t j) {
                        return j == 2 * m ? end : a.u + 0.5 * (end - a.u) * (1.0 - std::cos(std::numbers::pi * (double)j / (double)(2 * m)));
                    };
                    std::vector<gp_Pnt2d> out(2 * m + 1);
                    out[m] = gp_Pnt2d(t(m), root);
                    for (size_t j = m + 1; j <= 2 * m; ++j)
                        out[j] = gp_Pnt2d(t(j), NearestRoot(along(j == 2 * m ? b.u : t(j)), j == m + 1 ? root : Predicted(out[j - 2], out[j - 1], t(j))));
                    for (size_t j = m; j-- > 0;)
                        out[j] = gp_Pnt2d(t(j), NearestRoot(along(t(j)), j + 1 == m ? root : Predicted(out[j + 2], out[j + 1], t(j))));
                    out.front().SetY(Snapped(a, out.front().Y()));
                    out.back().SetY(Snapped(b, out.back().Y()));
                    return out;
                }
                // a branch runs on through a boundary where only the other one leaves the range
                bool RunsOn(const gp_Pnt2d &p, const Boundary &through) const {
                    return !through.isMeet && (through.isBottom || through.isTop) && p.Y() > v0 && p.Y() < v1;
                }
                // where the cut is not placed to OCC's precision (the surfaces nearly tangent, as about a crossing of two
                // branches: short pieces traced there came out as splines, not lines, fuzz seed 126) the two surfaces lie
                // within it of each other from one placed point to the next, and the curve takes the straight way between
                // them in (u, v); its ends are corners and stay
                void Straighten(std::vector<gp_Pnt2d> &curve) const {
                    size_t placed = 0;
                    for (size_t j = 1; j < curve.size(); ++j) {
                        if (j + 1 < curve.size() && !isPlaced(curve[j].X(), curve[j].Y()))
                            continue;
                        const double du = curve[j].X() - curve[placed].X(), dv = curve[j].Y() - curve[placed].Y();
                        for (size_t i = placed + 1; i < j; ++i)
                            curve[i].SetY(curve[placed].Y() + dv * (curve[i].X() - curve[placed].X()) / du);
                        placed = j;
                    }
                }

            public:
                RuledTracer(const Along &along, const Node &node, const Placed &isPlaced, double u0, double u1, double v0, double v1, bool isPeriodic,
                            size_t n)
                    : along(along), node(node), isPlaced(isPlaced), u0(u0), u1(u1), v0(v0), v1(v1), isPeriodic(isPeriodic), n(n) {}

                std::vector<std::vector<gp_Pnt2d>> Pieces(std::vector<gp_Pnt2d> &touches) const {
                    const std::vector<double> u = Samples();
                    const auto discriminant = [&](double x) { return along(x).Discriminant(); };
                    // two roots within OCC's tolerance of each other, or not told apart through rounding, meet
                    const auto meeting = [&](double x) { return along(x).Within(Precision::Confusion()); };
                    const Zeros meet = ZerosOf(discriminant, meeting, u);
                    std::vector<Boundary> all;
                    for (double x : meet.simple)
                        Add(all, x, {0.0, true});
                    for (double x : meet.doubled)
                        Add(all, x, {0.0, true, false, false, true});
                    AddEdgeCrossings(all, u, v0);
                    AddEdgeCrossings(all, u, v1);
                    if (!isPeriodic) {
                        all.push_back({u0});
                        all.push_back({u1});
                    }
                    std::vector<Boundary> at = Merged(all);
                    for (double x : meet.touching) {
                        const Quadratic q = along(x);
                        if (x >= u0 && x <= u1 && -0.5 * q.b / q.a > v0 && -0.5 * q.b / q.a < v1)
                            touches.emplace_back(x, -0.5 * q.b / q.a);
                    }
                    std::vector<std::vector<gp_Pnt2d>> out;
                    for (const Boundary &b : at)
                        if (IsRuling(b))
                            out.push_back({gp_Pnt2d(b.u, v0), gp_Pnt2d(b.u, 0.5 * (v0 + v1)), gp_Pnt2d(b.u, v1)});
                    if (isPeriodic) {
                        Boundary wrap = at.empty() ? Boundary{u0} : at.front();
                        if (at.empty())
                            at.push_back(wrap);
                        wrap.turn = 2.0 * std::numbers::pi;
                        at.push_back(wrap);
                    }
                    // a branch that runs on through a boundary is one curve: its pieces on either side end there on one
                    // point, bit for bit (the same quadratic's same root). from, to: the boundary a curve starts at and the
                    // one it runs on through (none: it ends)
                    std::vector<std::vector<gp_Pnt2d>> curves;
                    std::vector<size_t> from, to;
                    for (size_t k = 0; k + 1 < at.size(); ++k) {
                        const double end = at[k + 1].u + at[k + 1].turn;
                        if (end - at[k].u <= Tolerance(at[k].u))
                            continue;
                        const Quadratic q = along(0.5 * (at[k].u + end));
                        if (q.Discriminant() < 0.0)
                            continue;
                        const std::array<double, 2> r = q.Roots();
                        for (size_t i = 0; i < 2; ++i) {
                            if (!(r[i] > v0 && r[i] < v1 && (i == 0 || r[1] != r[0])))
                                continue;
                            std::vector<gp_Pnt2d> piece = Branch(at[k], at[k + 1], r[i]);
                            size_t c = 0;
                            while (c < curves.size() && !(to[c] == k && curves[c].back().Y() == piece.front().Y()))
                                ++c;
                            if (c == curves.size()) {
                                curves.push_back({piece.front()});
                                from.push_back(k);
                                to.push_back(none);
                            }
                            curves[c].insert(curves[c].end(), piece.begin() + 1, piece.end());
                            to[c] = RunsOn(piece.back(), at[k + 1]) ? k + 1 : none;
                        }
                    }
                    // round the face the last boundary is the first, a turn on: a curve that runs on through it goes on as the
                    // one that starts at the first (itself, where it goes round once)
                    for (size_t c = 0; c < curves.size(); ++c) {
                        size_t d = 0;
                        while (d < curves.size() && !(d != c && to[c] != none && to[c] + 1 == at.size() && from[d] == 0 && !curves[d].empty() &&
                                                      curves[c].back().Y() == curves[d].front().Y()))
                            ++d;
                        if (d == curves.size())
                            continue;
                        for (size_t j = 1; j < curves[d].size(); ++j)
                            curves[c].emplace_back(curves[d][j].X() + at.back().turn, curves[d][j].Y());
                        to[c] = to[d];
                        to[d] = none;
                        curves[d].clear();
                    }
                    for (std::vector<gp_Pnt2d> &c : curves) {
                        if (c.empty())
                            continue;
                        Straighten(c);
                        out.push_back(std::move(c));
                    }
                    return out;
                }
        };

        struct BranchAt {
            size_t count = 0;
            int label = -1;
        };

        // a branch of a line cut over one stretch from u = from to u = to (to < from going back), its label telling it from
        // the stretch's other branches; at a fold end (isFold*) its v there (vFrom, vTo). Polynomial lines: the stretch's
        // root count, and at an end on another branch's event the line there may hold the next stretch's roots, among which
        // the branch has its label there (atFrom, atTo; fuzz seed 2023: a pair born below it took its label at the event)
        struct LineRun {
            double from, to;
            int label;
            bool isFoldFrom, isFoldTo;
            double vFrom = 0.0, vTo = 0.0;
            size_t count = 0;
            BranchAt atFrom{}, atTo{};
        };

        // closed: it ends where it starts, its u moved on by its last run's end less its first's start (a turn round the face;
        // 0 round a loop between folds)
        struct LinePath {
            std::vector<LineRun> runs;
            bool isClosed = false;
        };

        std::vector<double> ChebyshevRoots(const std::vector<double> &c);

        std::vector<double> MonotoneBreaks(const std::vector<double> &derivative) {
            std::vector<double> at{-1.0};
            for (double x : ChebyshevRoots(derivative))
                if (x > -1.0 && x < 1.0)
                    at.push_back(x);
            at.push_back(1.0);
            return at;
        }

        std::vector<double> ValuesAt(const std::vector<double> &c, const std::vector<double> &at) {
            std::vector<double> y;
            for (double x : at)
                y.push_back(ChebyshevAt(c, x));
            return y;
        }

        struct Bracket {
            double lo, hi;
        };

        // one bracket of no width where a break's value is 0
        std::vector<Bracket> SignChanges(const std::vector<double> &at, const std::vector<double> &y) {
            std::vector<Bracket> out;
            for (size_t k = 0; k + 1 < at.size(); ++k) {
                if (y[k] == 0.0) {
                    if (out.empty() || out.back().hi != at[k])
                        out.push_back({at[k], at[k]});
                } else if ((y[k] > 0.0) != (y[k + 1] > 0.0))
                    out.push_back({at[k], at[k + 1]});
            }
            if (y.back() == 0.0 && (out.empty() || out.back().hi != at.back()))
                out.push_back({at.back(), at.back()});
            return out;
        }

        // c monotone on the bracket: Newton's steps on its derivative, a halving where a step would leave the bracket, until a
        // step no longer moves or the bracket is a double's resolution of it (where halvings alone end)
        double MonotoneRoot(const std::vector<double> &c, const std::vector<double> &derivative, Bracket b) {
            if (b.lo == b.hi)
                return b.lo;
            const bool isLoAbove = ChebyshevAt(c, b.lo) >= 0.0;
            double x = 0.5 * (b.lo + b.hi);
            for (int k = 0; k < halvings; ++k) {
                const double y = ChebyshevAt(c, x);
                ((y >= 0.0) == isLoAbove ? b.lo : b.hi) = x;
                const double mid = 0.5 * (b.lo + b.hi), step = x - y / ChebyshevAt(derivative, x);
                if (!(mid > b.lo && mid < b.hi))
                    return mid;
                if (step == x)
                    return x;
                x = step > b.lo && step < b.hi ? step : mid;
            }
            return x;
        }

        // c(i, j) the coefficient of T_i(s) T_j(x), s and x on [-1, 1]
        struct Chebyshev2 {
            size_t rows = 0, cols = 0;
            std::vector<double> c;

            Chebyshev2(size_t rows, size_t cols, double fill = 0.0) : rows(rows), cols(cols), c(rows * cols, fill) {}
            double &At(size_t i, size_t j) { return c[i * cols + j]; }
            double At(size_t i, size_t j) const { return c[i * cols + j]; }
            std::vector<double> Row(size_t i) const { return {c.begin() + (std::ptrdiff_t)(i * cols), c.begin() + (std::ptrdiff_t)((i + 1) * cols)}; }
            std::vector<double> Column(size_t j) const {
                std::vector<double> out(rows);
                for (size_t i = 0; i < rows; ++i)
                    out[i] = At(i, j);
                return out;
            }
            Chebyshev2 AlongS() const {
                Chebyshev2 out(rows - 1, cols);
                for (size_t j = 0; j < cols; ++j) {
                    const std::vector<double> d = ChebyshevDerivative(Column(j));
                    for (size_t i = 0; i + 1 < rows; ++i)
                        out.At(i, j) = d[i];
                }
                return out;
            }
            Chebyshev2 AlongX() const {
                Chebyshev2 out(rows, cols - 1);
                for (size_t i = 0; i < rows; ++i) {
                    const std::vector<double> d = ChebyshevDerivative(Row(i));
                    for (size_t j = 0; j + 1 < cols; ++j)
                        out.At(i, j) = d[j];
                }
                return out;
            }
            double Mass() const {
                double sum = 0.0;
                for (double x : c)
                    sum += std::abs(x);
                return sum;
            }
            double MassAlongS() const {
                double sum = 0.0;
                for (size_t k = cols; k < c.size(); ++k)
                    sum += std::abs(c[k]);
                return sum;
            }
            double MassAlongX() const {
                double sum = 0.0;
                for (size_t k = 0; k < c.size(); ++k)
                    sum += k % cols == 0 ? 0.0 : std::abs(c[k]);
                return sum;
            }
            std::vector<double> AtS(double s) const {
                std::vector<double> out(cols);
                for (size_t j = 0; j < cols; ++j)
                    out[j] = ChebyshevAt(Column(j), s);
                return out;
            }
            std::vector<double> AtX(double x) const {
                std::vector<double> out(rows);
                for (size_t i = 0; i < rows; ++i)
                    out[i] = ChebyshevAt(Row(i), x);
                return out;
            }
            double At(double s, double x) const { return ChebyshevAt(AtX(x), s); }
            // T_i T_k = (T_(i + k) + T_|i - k|) / 2 along each variable
            Chebyshev2 Times(const Chebyshev2 &o) const {
                Chebyshev2 out(rows + o.rows - 1, cols + o.cols - 1);
                for (size_t i = 0; i < rows; ++i)
                    for (size_t j = 0; j < cols; ++j)
                        for (size_t k = 0; k < o.rows; ++k)
                            for (size_t l = 0; l < o.cols; ++l) {
                                const double w = 0.25 * At(i, j) * o.At(k, l);
                                const size_t is = i + k, id = i > k ? i - k : k - i, js = j + l, jd = j > l ? j - l : l - j;
                                out.At(is, js) += w;
                                out.At(id, js) += w;
                                out.At(is, jd) += w;
                                out.At(id, jd) += w;
                            }
                return out;
            }
        };

        // `ChebyshevOf`'s weights: c_k the sum of w(k, j) times the value at x_j
        Chebyshev2 ChebyshevWeights(size_t d) {
            Chebyshev2 w(d + 1, d + 1);
            for (size_t k = 0; k <= d; ++k)
                for (size_t j = 0; j <= d; ++j)
                    w.At(k, j) = (j == 0 || j == d ? 0.5 : 1.0) * std::cos(std::numbers::pi * (double)(j * k % (2 * d)) / (double)d) * (k == 0 || k == d ? 1.0 : 2.0) /
                                 (double)d;
            return w;
        }

        // ws, wx: the weights along s and along x
        Chebyshev2 Chebyshev2Of(const Chebyshev2 &values, const Chebyshev2 &ws, const Chebyshev2 &wx) {
            Chebyshev2 rowwise(values.rows, values.cols), out(values.rows, values.cols);
            for (size_t i = 0; i < values.rows; ++i)
                for (size_t k = 0; k < values.cols; ++k)
                    for (size_t j = 0; j < values.cols; ++j)
                        rowwise.At(i, k) += wx.At(k, j) * values.At(i, j);
            for (size_t j = 0; j < values.cols; ++j)
                for (size_t k = 0; k < values.rows; ++k)
                    for (size_t i = 0; i < values.rows; ++i)
                        out.At(k, j) += ws.At(k, i) * rowwise.At(i, j);
            return out;
        }

        struct Range {
            double lo, hi;

            bool IsOfOneSign() const { return lo > 0.0 || hi < 0.0; }
        };

        // a form and the bound of each of its coefficients' rounding, carried through the derivatives (the bound's terms all add)
        struct Bounded {
            Chebyshev2 f, r;

            Bounded AlongS() const { return {f.AlongS(), r.AlongS()}; }
            Bounded AlongX() const { return {f.AlongX(), r.AlongX()}; }
            // the constant term less and plus every other term's bound (|T_i| <= 1) and the rounding's
            Range Values() const {
                const double b = f.Mass() - std::abs(f.c[0]) + r.Mass();
                return {f.c[0] - b, f.c[0] + b};
            }
            bool IsZero() const { return f.Mass() <= r.Mass(); }
            // the product's rounding: each factor's through the other's size, and its own sums' (as many as both forms'
            // terms)
            Bounded Times(const Bounded &o) const {
                const Chebyshev2 product = f.Times(o.f);
                Chebyshev2 rounding(product.rows, product.cols);
                rounding.c[0] = f.Mass() * o.r.Mass() + r.Mass() * o.f.Mass() + r.Mass() * o.r.Mass() +
                                std::numeric_limits<double>::epsilon() * (double)(f.c.size() * o.f.c.size()) * f.Mass() * o.f.Mass();
                return {product, rounding};
            }
            // of one shape
            Bounded Minus(const Bounded &o) const {
                Bounded out = *this;
                for (size_t k = 0; k < out.f.c.size(); ++k) {
                    out.f.c[k] -= o.f.c[k];
                    out.r.c[k] += o.r.c[k];
                }
                return out;
            }
        };

        Range Times(Range a, Range b) {
            const double p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
            return {std::min({p[0], p[1], p[2], p[3]}), std::max({p[0], p[1], p[2], p[3]})};
        }

        // a d - b c
        Range Determinant(Range a, Range b, Range c, Range d) {
            const Range p = Times(a, d), q = Times(b, c);
            return {p.lo - q.hi, p.hi - q.lo};
        }

        double Node(double a, double b, size_t j, size_t n) { return 0.5 * (a + b) + 0.5 * (b - a) * std::cos(std::numbers::pi * (double)j / (double)n); }

        // across a face's lines u = middle + 4 atan(s) where u is an angle (an equation of trigonometric degree k in u, times
        // (1 + s^2)^(2 k), a polynomial of degree 4 k in s), else u = s; degree: the equation's in s
        struct Across {
            size_t degree;
            bool isAngle;
            double middle = 0.0;

            double U(double s) const { return isAngle ? middle + 4.0 * std::atan(s) : s; }
            double S(double u) const { return isAngle ? std::tan(0.25 * (u - middle)) : u; }
            double Lift(double s) const {
                double w = 1.0;
                for (size_t k = 0; isAngle && k < degree / 2; ++k)
                    w *= 1.0 + s * s;
                return w;
            }
        };

        // an equation of known degree in two variables u, v over a box of them (each through its `Across`: the equation
        // times both lifts a polynomial in (s, x)), searched for the points where a pair of its forms is 0
        template <class Value, class Rounding, class Tolerance>
        class PolynomialBox {
            public:
                // det: the pair's Jacobian determinant there
                struct Solution {
                    double u, v, det;
                };

            private:
                // open: each of the two pairs still searched on it
                struct Box {
                    double s0, s1, x0, x1;
                    std::array<bool, 2> open{true, true};
                };
                const Value &value;
                const Rounding &rounding;
                const Tolerance &tolerance;
                Across first, second;
                Box whole;

                // the equation on the box in Chebyshev form (s and x each mapped to [-1, 1]) and each coefficient's rounding
                // (the transform sums values with weights of 2 at most along each variable)
                Bounded FormOn(const Box &b, const Chebyshev2 &ws, const Chebyshev2 &wx) const {
                    Chebyshev2 values(first.degree + 1, second.degree + 1);
                    double rounded = 0.0;
                    for (size_t i = 0; i <= first.degree; ++i) {
                        const double s = Node(b.s0, b.s1, i, first.degree), u = first.U(s);
                        for (size_t j = 0; j <= second.degree; ++j) {
                            const double x = Node(b.x0, b.x1, j, second.degree), v = second.U(x), lift = first.Lift(s) * second.Lift(x);
                            values.At(i, j) = value(u, v) * lift;
                            rounded = std::max(rounded, rounding(u, v) * lift);
                        }
                    }
                    return {Chebyshev2Of(values, ws, wx), Chebyshev2(first.degree + 1, second.degree + 1, 4.0 * rounded)};
                }
                // Newton on the pair from the box's middle, in its own [-1, 1] coordinates, until its step no longer shrinks (the
                // rounding reached) or is below a double's resolution: the point where it settles inside the box with both
                // forms within their rounding there, and the Jacobian's determinant there
                static std::optional<std::array<double, 3>> ZeroIn(const Bounded &g, const Bounded &h) {
                    const Chebyshev2 gs = g.f.AlongS(), gx = g.f.AlongX(), hs = h.f.AlongS(), hx = h.f.AlongX();
                    double s = 0.0, x = 0.0, last = std::numeric_limits<double>::infinity(), det = 0.0;
                    for (int k = 0; k < halvings; ++k) {
                        const double a = gs.At(s, x), b = gx.At(s, x), c = hs.At(s, x), d = hx.At(s, x), vg = g.f.At(s, x), vh = h.f.At(s, x);
                        det = a * d - b * c;
                        const double ds = (d * vg - b * vh) / det, dx = (a * vh - c * vg) / det, step = std::abs(ds) + std::abs(dx);
                        if (!std::isfinite(step))
                            return std::nullopt;
                        if (step >= last)
                            break;
                        s -= ds;
                        x -= dx;
                        last = step;
                        if (std::abs(s) > 2.0 || std::abs(x) > 2.0)
                            return std::nullopt;
                        if (step <= 8.0 * std::numeric_limits<double>::epsilon())
                            break;
                    }
                    const bool isZero = std::abs(g.f.At(s, x)) <= g.r.Mass() && std::abs(h.f.At(s, x)) <= h.r.Mass();
                    return isZero && s >= -1.0 && s < 1.0 && x >= -1.0 && x < 1.0 ? std::optional(std::array{s, x, det}) : std::nullopt;
                }

                // no fold and no point where the normals are parallel on the cut, along a valley. Where the equation's second
                // slope along the lines keeps one sign on the box, each line has one extremum at most on it, and where that
                // lies inside the box the extrema form the valley, whose stretches end where the slope along the lines is 0 on
                // the box's x sides; along a stretch the equation h has h'' = (F_ss F_xx - F_sx^2) / F_xx, bounded on the box
                // (the determinant as one form: bounded factor by factor its cancellation was lost, the plane on a torus moved
                // by 1e-8 never cleared), so between two of its points h lies within bend d^2 / 8 of the line through them.
                // Clear where on every stretch h keeps one sign beyond that (no two roots meet on a line: a gap, or a band of
                // two cuts), or stays within what a point OCC's precision off the other surface takes (`LineTolerance`): the
                // faces lie within OCC's precision of each other along it, a touch, left out. The rest is searched as any box (h sampled at a few points
                // alone missed the narrow dip of a near fork: fuzz seeds 3154, 3004), and so is a box whose slope along the
                // lines comes within its rounding of 0 at an end or turn of an x side's: the valley runs along that side or
                // touches it, its stretches' ends unknown (a torus with a box face tangent to it twice: its mirror plane the
                // window's middle, its near fork's folds on the box edge there, fuzz seed 3014)
                bool IsClearAlongValley(const Box &b, const Bounded &f) const {
                    const Bounded slope = f.AlongX(), across = f.AlongS(), secondSlope = slope.AlongX();
                    const Range fxx = secondSlope.Values();
                    if (!fxx.IsOfOneSign())
                        return false;
                    const std::vector<double> lo = slope.f.AtX(-1.0), hi = slope.f.AtX(1.0);
                    std::vector<double> ends{-1.0, 1.0};
                    for (const std::vector<double> *side : {&lo, &hi}) {
                        for (const double y : ValuesAt(*side, MonotoneBreaks(ChebyshevDerivative(*side))))
                            if (std::abs(y) <= slope.r.Mass())
                                return false;
                        for (const double e : ChebyshevRoots(*side))
                            ends.push_back(e);
                    }
                    std::sort(ends.begin(), ends.end());
                    const size_t m = f.f.rows - 1;
                    // the determinant's form only on a box with a stretch (its product the dearest step)
                    std::optional<double> bend;
                    for (size_t k = 0; k + 1 < ends.size(); ++k) {
                        const double mid = 0.5 * (ends[k] + ends[k + 1]), half = 0.5 * (ends[k + 1] - ends[k]);
                        if (!(half > 0.0) || (ChebyshevAt(lo, mid) > 0.0) == (ChebyshevAt(hi, mid) > 0.0))
                            continue;
                        if (!bend) {
                            const Range det = across.AlongS().Times(secondSlope).Minus(across.AlongX().Times(across.AlongX())).Values();
                            bend = std::max(std::abs(det.lo), std::abs(det.hi)) / std::min(std::abs(fxx.lo), std::abs(fxx.hi));
                        }
                        const auto isClear = [&](size_t n) {
                            std::vector<double> s(n + 1), h(n + 1), within(n + 1);
                            for (size_t j = 0; j <= n; ++j) {
                                s[j] = mid + half * std::cos(std::numbers::pi * (double)j / (double)n);
                                const std::vector<double> q = slope.f.AtS(s[j]);
                                const double x = MonotoneRoot(q, ChebyshevDerivative(q), {-1.0, 1.0});
                                h[j] = f.f.At(s[j], x);
                                const double sg = 0.5 * (b.s0 + b.s1) + 0.5 * (b.s1 - b.s0) * s[j], xg = 0.5 * (b.x0 + b.x1) + 0.5 * (b.x1 - b.x0) * x;
                                within[j] = tolerance(first.U(sg), second.U(xg)) * first.Lift(sg) * second.Lift(xg);
                            }
                            bool isTouching = true, isApart = true;
                            for (size_t j = 0; j < n; ++j) {
                                const double stray = 0.125 * *bend * (s[j] - s[j + 1]) * (s[j] - s[j + 1]);
                                isTouching = isTouching && std::max(std::abs(h[j]), std::abs(h[j + 1])) + stray <= std::min(within[j], within[j + 1]);
                                isApart = isApart && (h[j] > 0.0) == (h[0] > 0.0) && (h[j + 1] > 0.0) == (h[0] > 0.0) && std::abs(h[j]) > stray &&
                                          std::abs(h[j + 1]) > stray;
                            }
                            return isTouching || isApart;
                        };
                        // the stray falls with the points' spacing squared, 4 times per doubling (the box's own degree left it 1
                        // to 30 times too large along a plane on a torus moved by 1e-8); past 64 points the box is searched
                        // as any other
                        for (size_t n = m; !isClear(n); n *= 2)
                            if (2 * n > 64)
                                return false;
                    }
                    return true;
                }

            public:
                PolynomialBox(const Value &value, const Rounding &rounding, const Tolerance &tolerance, Across first, Across second, double u0, double u1, double v0,
                              double v1)
                    : value(value), rounding(rounding), tolerance(tolerance), first(first), second(second), whole{first.S(u0), first.S(u1), second.S(v0), second.S(v1)} {}

                // the points where both forms of each of two pairs of the equation's forms are 0 (pair: the two from a box's
                // form; the first the folds' (F, F_x), the second the slopes' (F_s, F_x), as `IsClearAlongValley` reads them),
                // in one pass, each box's form computed once: a box clear along a valley closed for both; else closed for a pair
                // where either form keeps one sign or its isClear rules it out, or where the pair's Jacobian keeps one sign and
                // Newton finds its one point;
                // else halved across the variable the equation varies most along (a feature along one variable costs boxes
                // only across it). None at all past the budget: the points not isolated
                template <class PairA, class ClearA, class PairB, class ClearB>
                std::optional<std::array<std::vector<Solution>, 2>> SolvedTogether(const PairA &pairA, const ClearA &isClearA, const PairB &pairB,
                                                                                   const ClearB &isClearB) const {
                    static Timer searching("planex Shearing box search");
                    Region reg(searching);
                    // far more boxes than isolated points need (a few dozen each), and the cut's length at a box's width of
                    // 1/64 of the face (proving no fold along it)
                    constexpr size_t budget = 4096;
                    const Chebyshev2 ws = ChebyshevWeights(first.degree), wx = ChebyshevWeights(second.degree);
                    std::vector<Box> open{whole};
                    std::array<std::vector<Solution>, 2> out;
                    for (size_t boxes = 0; !open.empty(); ++boxes) {
                        if (boxes == budget)
                            return std::nullopt;
                        Box b = open.back();
                        open.pop_back();
                        const Bounded f = FormOn(b, ws, wx);
                        const std::array<std::array<Bounded, 2>, 2> pairs{pairA(f), pairB(f)};
                        const std::array<bool, 2> clear{isClearA(f), isClearB(f)};
                        if (IsClearAlongValley(b, f))
                            continue;
                        for (size_t k = 0; k < 2; ++k) {
                            if (!b.open[k])
                                continue;
                            const std::array<Bounded, 2> &gh = pairs[k];
                            if (clear[k] || gh[0].Values().IsOfOneSign() || gh[1].Values().IsOfOneSign()) {
                                b.open[k] = false;
                                continue;
                            }
                            const Bounded gs = gh[0].AlongS(), gx = gh[0].AlongX(), hs = gh[1].AlongS(), hx = gh[1].AlongX();
                            if (!Determinant(gs.Values(), gx.Values(), hs.Values(), hx.Values()).IsOfOneSign())
                                continue;
                            if (const std::optional<std::array<double, 3>> p = ZeroIn(gh[0], gh[1])) {
                                const double s = 0.5 * (b.s0 + b.s1) + 0.5 * (b.s1 - b.s0) * (*p)[0], x = 0.5 * (b.x0 + b.x1) + 0.5 * (b.x1 - b.x0) * (*p)[1];
                                out[k].push_back({first.U(s), second.U(x), (*p)[2]});
                                b.open[k] = false;
                            }
                        }
                        if (!b.open[0] && !b.open[1])
                            continue;
                        const double sm = 0.5 * (b.s0 + b.s1), xm = 0.5 * (b.x0 + b.x1);
                        const bool isAcross = f.f.MassAlongS() >= f.f.MassAlongX();
                        open.push_back(isAcross ? Box{b.s0, sm, b.x0, b.x1, b.open} : Box{b.s0, b.s1, b.x0, xm, b.open});
                        open.push_back(isAcross ? Box{sm, b.s1, b.x0, b.x1, b.open} : Box{b.s0, b.s1, xm, b.x1, b.open});
                    }
                    return out;
                }
        };


        std::vector<double> ChebyshevRoots(const std::vector<double> &c) {
            if (c.size() <= 1)
                return {};
            const std::vector<double> derivative = ChebyshevDerivative(c), at = MonotoneBreaks(derivative);
            std::vector<double> out;
            for (const Bracket &b : SignChanges(at, ValuesAt(c, at)))
                out.push_back(MonotoneRoot(c, derivative, b));
            return out;
        }

        // a ruled face's lines against a quadric: a quadratic per ruling. Clean: the discriminant's zeros all simple (no
        // branches crossing, none touching). Between two folds (its zeros) each root keeps the sign of its slope along the
        // ruling, 2 a v + b = sign * sqrt(discriminant): that sign is a run's label
        // a ruled face's discriminant across its rulings (u through `Across` from `from` to `to`), a polynomial in s: its
        // monotone pieces' ends and its values there, its double zeros taken out (an extremum within the meeting of two
        // roots, OCC's precision or not told apart through rounding, between neighbours of one sign: set to its neighbour's
        // value), each kept with whether it is reached from above (two branches crossing, a fork) or from below (a touch).
        // isTouching: within the meeting of two roots all along, every ruling touches the other surface: a curve the faces
        // touch along, no fold and no point
        struct Discriminant {
            std::vector<double> c, derivative, at, y;
            double s0 = 0.0, s1 = 0.0;
            std::vector<std::pair<double, bool>> doubled;
            bool isTouching = false;

            double S(double x) const { return 0.5 * (s0 + s1) + 0.5 * (s1 - s0) * x; }
        };

        template <class Along>
        Discriminant DiscriminantOf(const Along &along, const Across &across, double from, double to) {
            Discriminant d;
            d.s0 = across.S(from);
            d.s1 = across.S(to);
            std::vector<double> values(across.degree + 1);
            for (size_t i = 0; i <= across.degree; ++i) {
                const double si = Node(d.s0, d.s1, i, across.degree);
                values[i] = along(across.U(si)).Discriminant() * across.Lift(si);
            }
            d.c = ChebyshevOf(values);
            d.derivative = ChebyshevDerivative(d.c);
            d.at = MonotoneBreaks(d.derivative);
            d.y = ValuesAt(d.c, d.at);
            const auto isMeeting = [&](size_t k) {
                const double sk = d.S(d.at[k]);
                return std::abs(d.y[k]) <= along(across.U(sk)).Within(Precision::Confusion()) * across.Lift(sk);
            };
            d.isTouching = true;
            for (size_t k = 0; d.isTouching && k < d.at.size(); ++k)
                d.isTouching = isMeeting(k);
            if (d.isTouching)
                return d;
            for (size_t k = 1; k + 1 < d.at.size(); ++k) {
                const double sk = d.S(d.at[k]);
                if (!isMeeting(k) || (d.y[k - 1] > 0.0) != (d.y[k + 1] > 0.0))
                    continue;
                d.doubled.emplace_back(across.U(sk), d.y[k + 1] > 0.0);
                d.y[k] = d.y[k - 1];
            }
            return d;
        }

        template <class Along>
        class QuadraticLines {
            private:
                const Along &along;
                Across across;
                double u0, span;
                bool isPeriodic;
                size_t n;
                double lo = 0.0, hi = 0.0;

                double FoldRoot(double u) const {
                    const Quadratic q = along(u);
                    return -0.5 * q.b / q.a;
                }
                LineRun RunOf(double a, double b, int sign, bool isFoldA, bool isFoldB) const {
                    return {a, b, sign, isFoldA, isFoldB, isFoldA ? FoldRoot(a) : 0.0, isFoldB ? FoldRoot(b) : 0.0};
                }
                // the equation along every sampled line a constant (its a and b within their rounding of 0) of one sign beyond
                // its rounding: parallel planes, coaxial cylinders, no cut (a constant read as two roots meeting gave the
                // pair up: fuzz seeds 5, 7, 9, a cylinder's caps)
                bool IsCutNowhere() const {
                    const double h = span / (double)n;
                    const bool isBelow = std::signbit(along(u0 - h).c);
                    for (size_t k = 0; k < n + 3; ++k) {
                        const Quadratic q = along(u0 + h * ((double)k - 1.0));
                        if (std::abs(q.a) > q.errA || std::abs(q.b) > q.errB || std::abs(q.c) <= q.errC || std::signbit(q.c) != isBelow)
                            return false;
                    }
                    return true;
                }
                // the discriminant's zeros where it changes sign. Where it only reaches 0 from below, the surfaces touch
                // without crossing (a point; within its rounding of 0 on a line, its two roots one): left out, no fold
                //. None where it reaches 0 from above on the face: two branches crossing there, a fork
                std::optional<std::vector<double>> Folds() const {
                    const double h = span / (double)n;
                    std::vector<double> u(n + 3);
                    for (size_t k = 0; k < u.size(); ++k)
                        u[k] = u0 + h * ((double)k - 1.0);
                    // a line along which the equation is a constant is no touch: the cut runs along the lines (two cylinders
                    // on parallel axes: rulings), not across them (fuzz seeds 13, 20, 85: taken for touches, the cut lost)
                    for (double x : u)
                        if (const Quadratic q = along(x); std::abs(q.a) <= q.errA && std::abs(q.b) <= q.errB)
                            return std::nullopt;
                    // the discriminant's zeros from its monotone pieces, none missed between rulings; a double zero no fold (a
                    // touch, or two branches crossing: a fork, a junction from `SpecialPointsOf`)
                    const Discriminant d = DiscriminantOf(along, across, u.front(), u.back());
                    std::vector<double> out;
                    if (d.isTouching)
                        return out;
                    for (const Bracket &b : SignChanges(d.at, d.y))
                        if (const double x = across.U(d.S(MonotoneRoot(d.c, d.derivative, b))); !isPeriodic || (x >= lo && x < hi))
                            out.push_back(x);
                    std::sort(out.begin(), out.end());
                    return out;
                }

            public:
                QuadraticLines(const Along &along, Across across, double u0, double span, bool isPeriodic, size_t n)
                    : along(along), across(across), u0(u0), span(span), isPeriodic(isPeriodic), n(n) {
                    const double h = span / (double)n;
                    lo = isPeriodic ? u0 : u0 - h;
                    hi = isPeriodic ? u0 + span : u0 + span + h;
                    this->across.middle = u0 + 0.5 * span;
                }
                bool IsPeriodic() const { return isPeriodic; }
                double Span() const { return span; }
                double Root(double u, const LineRun &run) const {
                    const Quadratic q = along(u);
                    const bool isUp = !std::signbit(q.b);
                    const double r = std::sqrt(std::max(q.Discriminant(), 0.0)), m = -0.5 * (q.b + (isUp ? r : -r));
                    return (run.label > 0) == isUp ? q.c / m : m / q.a;
                }
                std::optional<std::vector<LinePath>> Paths() const {
                    static Timer quadratic("planex Shearing quadratic lines");
                    Region reg(quadratic);
                    if (IsCutNowhere())
                        return std::vector<LinePath>{};
                    const std::optional<std::vector<double>> folds = Folds();
                    if (!folds)
                        return std::nullopt;
                    // two roots apart beyond their meeting (within it the line only touches the cut)
                    const auto isCut = [&](double a, double b) {
                        const Quadratic q = along(0.5 * (a + b));
                        return q.Discriminant() > q.Within(Precision::Confusion());
                    };
                    std::vector<LinePath> out;
                    if (isPeriodic && folds->empty()) {
                        if (isCut(lo, hi))
                            for (int sign : {1, -1})
                                out.push_back({{RunOf(lo, hi, sign, false, false)}, true});
                        return out;
                    }
                    if (isPeriodic) {
                        if (folds->size() % 2 != 0)
                            return std::nullopt;
                        for (size_t k = 0; k < folds->size(); ++k) {
                            const double a = (*folds)[k], b = k + 1 < folds->size() ? (*folds)[k + 1] : folds->front() + span;
                            if (isCut(a, b))
                                out.push_back({{RunOf(a, b, 1, true, true), RunOf(b, a, -1, true, true)}, true});
                        }
                        return out;
                    }
                    std::vector<double> at{lo};
                    at.insert(at.end(), folds->begin(), folds->end());
                    at.push_back(hi);
                    for (size_t k = 0; k + 1 < at.size(); ++k) {
                        const double a = at[k], b = at[k + 1];
                        const bool isFoldA = k > 0, isFoldB = k + 2 < at.size();
                        if (!isCut(a, b))
                            continue;
                        if (isFoldA && isFoldB)
                            out.push_back({{RunOf(a, b, 1, true, true), RunOf(b, a, -1, true, true)}, true});
                        else if (isFoldB)
                            out.push_back({{RunOf(a, b, 1, false, true), RunOf(b, a, -1, true, false)}, false});
                        else if (isFoldA)
                            out.push_back({{RunOf(b, a, 1, false, true), RunOf(a, b, -1, true, false)}, false});
                        else
                            for (int sign : {1, -1})
                                out.push_back({{RunOf(a, b, sign, false, false)}, false});
                    }
                    return out;
                }
        };

        // a face's lines against a surface whose equation along each line is a polynomial of a known degree in the line's
        // parameter t (a ruled face against a torus: a quartic in v; a sphere's meridian: t = tan(v / 2), degree 4 against a
        // quadric, 8 against a torus), held in Chebyshev form on the window w0 to w1 of t, its real roots there by the
        // derivative's roots, bisected between; v = toV(t). Clean: on the sampled lines no extremum of it within its rounding of 0 (no branches
        // crossing, none touching). Between two events (a fold, where two roots meet; a root through the window's end) a
        // point's label is its root's place in v order
        template <class Value, class Rounding, class ToV>
        class PolynomialLines {
            private:
                // a change of the root count between lines a rounding of u apart: grown or shrunk by two at each fold (each
                // pair from its index in folds on the side with more, meeting at its v in vs; two at one u where the cut is
                // mirrored across the lines, fuzz seed 2040), by one through the window's bottom or top
                struct Event {
                    double u;
                    size_t left, right;
                    std::vector<size_t> folds;
                    std::vector<double> vs;
                    bool isBottom = false;
                };
                // extrema: the polynomial's values at its extrema inside the window, in order along the line
                struct Line {
                    double u;
                    std::vector<double> roots;
                    std::vector<double> extrema;
                };

                const Value &value;
                const Rounding &rounding;
                const ToV &toV;
                size_t degree;
                Across across;
                double w0, w1, u0, span;
                bool isPeriodic;
                size_t n;
                bool isPoleTouched;
                const std::vector<double> &folds;
                double lo = 0.0, hi = 0.0;

                std::vector<double> Coefficients(double u) const {
                    std::vector<double> values(degree + 1);
                    for (size_t j = 0; j <= degree; ++j)
                        values[j] = value(u, 0.5 * (w0 + w1) + 0.5 * (w1 - w0) * std::cos(std::numbers::pi * (double)j / (double)degree));
                    return ChebyshevOf(values);
                }
                double T(double x) const { return 0.5 * (w0 + w1) + 0.5 * (w1 - w0) * x; }
                bool IsNearZero(double u, const std::vector<double> &at, const std::vector<double> &y, size_t k) const {
                    return std::abs(y[k]) <= rounding(u, T(at[k]));
                }
                bool IsTouch(double u, const std::vector<double> &at, const std::vector<double> &y, size_t k) const {
                    return IsNearZero(u, at, y, k) && !IsNearZero(u, at, y, k - 1) && !IsNearZero(u, at, y, k + 1) && (y[k - 1] > 0.0) == (y[k + 1] > 0.0);
                }
                // a touch is left out here, so every line asked reads it alike: the sampled lines, the bisection to events, the
                // spans. On a turned sphere the breaks at a pole within the rounding of 0 as well: its cut about the common axis
                // is a circle, one at a pole has shrunk to it (fuzz seed 143: spheres touching)
                std::vector<double> Snapped(double u, const std::vector<double> &at, std::vector<double> y) const {
                    for (size_t k = 1; k + 1 < at.size(); ++k)
                        if (IsTouch(u, at, y, k))
                            y[k] = y[k - 1];
                    if (!isPoleTouched)
                        return y;
                    size_t first = 0, last = at.size() - 1;
                    while (first < last && IsNearZero(u, at, y, first))
                        ++first;
                    while (last > first && IsNearZero(u, at, y, last))
                        --last;
                    for (size_t k = 0; w0 == -1.0 && k < first; ++k)
                        y[k] = y[first];
                    for (size_t k = last + 1; w1 == 1.0 && k < at.size(); ++k)
                        y[k] = y[last];
                    return y;
                }
                // a line's polynomial, its derivative, the breaks and the values there (touches snapped), each computed once:
                // a count asks for no root, a run's root for its own bracket only
                struct Breaks {
                    std::vector<double> c, derivative, at, y, snapped;
                    std::vector<Bracket> changes;
                };
                Breaks BreaksAt(double u) const {
                    Breaks b;
                    b.c = Coefficients(u);
                    b.derivative = ChebyshevDerivative(b.c);
                    b.at = MonotoneBreaks(b.derivative);
                    b.y = ValuesAt(b.c, b.at);
                    b.snapped = Snapped(u, b.at, b.y);
                    b.changes = SignChanges(b.at, b.snapped);
                    return b;
                }
                double RootIn(const Breaks &b, size_t k) const { return toV(T(MonotoneRoot(b.c, b.derivative, b.changes[k]))); }
                std::vector<double> RootsOf(const Breaks &b) const {
                    std::vector<double> out;
                    for (size_t k = 0; k < b.changes.size(); ++k)
                        out.push_back(RootIn(b, k));
                    return out;
                }
                std::vector<double> Roots(double u) const { return RootsOf(BreaksAt(u)); }
                size_t Count(double u) const { return BreaksAt(u).changes.size(); }
                std::optional<Line> CleanLine(double u) const {
                    const Breaks b = BreaksAt(u);
                    Line line{u, RootsOf(b), {}};
                    for (size_t k = 1; k + 1 < b.at.size(); ++k) {
                        if (IsNearZero(u, b.at, b.snapped, k))
                            return std::nullopt;
                        line.extrema.push_back(b.y[k]);
                    }
                    return line;
                }
                // the u of every event, sorted: the folds (given) and where a root crosses an end of the window (the equation's
                // zeros along it)
                std::vector<double> EventUs() const {
                    std::vector<double> out = folds;
                    const double s0 = across.S(lo), s1 = across.S(hi);
                    for (const double x : {-1.0, 1.0}) {
                        std::vector<double> values(across.degree + 1);
                        for (size_t i = 0; i <= across.degree; ++i) {
                            const double s = Node(s0, s1, i, across.degree);
                            values[i] = value(across.U(s), T(x)) * across.Lift(s);
                        }
                        for (const double r : ChebyshevRoots(ChebyshevOf(values)))
                            out.push_back(across.U(0.5 * (s0 + s1) + 0.5 * (s1 - s0) * r));
                    }
                    std::sort(out.begin(), out.end());
                    return out;
                }
                // at a fold the two roots meet where the equation's slope along the line is 0: the critical point nearest v
                double CriticalNear(double u, double v) const {
                    double best = v, nearest = std::numeric_limits<double>::infinity();
                    for (double x : ChebyshevRoots(ChebyshevDerivative(Coefficients(u))))
                        if (const double w = toV(T(x)); std::abs(w - v) < nearest) {
                            nearest = std::abs(w - v);
                            best = w;
                        }
                    return best;
                }
                // the one of a's and b's roots lists that has more, without the run of k from i, as close to the other as can be
                // (each the nearest of a few known candidates)
                static size_t Dropped(const std::vector<double> &more, const std::vector<double> &fewer, size_t k) {
                    size_t best = 0;
                    double nearest = std::numeric_limits<double>::infinity();
                    for (size_t i = 0; i + k <= more.size(); ++i) {
                        double off = 0.0;
                        for (size_t j = 0; j < fewer.size(); ++j)
                            off = std::max(off, std::abs(fewer[j] - more[j < i ? j : j + k]));
                        if (off < nearest) {
                            nearest = off;
                            best = i;
                        }
                    }
                    return best;
                }
                // the longer of a's and b's roots lists without m pairs of neighbours, as close to the shorter as can be (the
                // nearest of the few ways to leave them out): the pairs' first indices, ascending
                static void ChoosePairs(const std::vector<double> &more, const std::vector<double> &fewer, size_t m, size_t from, std::vector<size_t> &at,
                                        double &nearest, std::vector<size_t> &best) {
                    if (at.size() == m) {
                        double off = 0.0;
                        size_t j = 0, p = 0;
                        for (size_t i = 0; i < more.size(); ++i) {
                            if (p < at.size() && i >= at[p]) {
                                if (i == at[p] + 1)
                                    ++p;
                                continue;
                            }
                            off = std::max(off, std::abs(fewer[j++] - more[i]));
                        }
                        if (off < nearest) {
                            nearest = off;
                            best = at;
                        }
                        return;
                    }
                    for (size_t i = from; i + 1 < more.size(); ++i) {
                        at.push_back(i);
                        ChoosePairs(more, fewer, m, i + 2, at, nearest, best);
                        at.pop_back();
                    }
                }
                static std::vector<size_t> PairsDropped(const std::vector<double> &more, const std::vector<double> &fewer, size_t m) {
                    std::vector<size_t> at, best;
                    double nearest = std::numeric_limits<double>::infinity();
                    ChoosePairs(more, fewer, m, 0, at, nearest, best);
                    return best;
                }
                // a count changed by an even number between two lines is folds: bisected towards them, a count in between
                // belongs to the far side (two meeting roots there closer than rounding tells apart: counted as one, they had
                // split one fold into two ends of a branch, fuzz seed 2047), the pairs read from the last lines with the full
                // counts
                bool Located(Line a, Line b, std::vector<Event> &out) const {
                    const size_t na = a.roots.size(), nb = b.roots.size();
                    if (na == nb)
                        return true;
                    const bool isFold = (na > nb ? na - nb : nb - na) % 2 == 0;
                    double ua = a.u, ub = b.u, full = b.u;
                    for (int k = 0; k < halvings; ++k) {
                        const double um = 0.5 * (ua + ub);
                        const size_t nm = Count(um);
                        if (nm == na)
                            ua = um;
                        else if (nm == nb) {
                            ub = um;
                            full = um;
                        } else if (isFold)
                            ub = um;
                        else {
                            const Line m{um, Roots(um)};
                            return Located(ua == a.u ? a : Line{ua, Roots(ua)}, m, out) && Located(m, full == b.u ? b : Line{full, Roots(full)}, out);
                        }
                    }
                    if (ua != a.u)
                        a = Line{ua, Roots(ua)};
                    if (full != b.u)
                        b = Line{full, Roots(full)};
                    const bool isRight = b.roots.size() > a.roots.size();
                    const std::vector<double> &more = isRight ? b.roots : a.roots, &fewer = isRight ? a.roots : b.roots;
                    Event e{0.5 * (a.u + b.u), a.roots.size(), b.roots.size()};
                    if ((more.size() - fewer.size()) % 2 == 0) {
                        e.folds = PairsDropped(more, fewer, (more.size() - fewer.size()) / 2);
                        for (const size_t i : e.folds)
                            e.vs.push_back(CriticalNear(e.u, 0.5 * (more[i] + more[i + 1])));
                    } else if (more.size() == fewer.size() + 1)
                        e.isBottom = Dropped(more, fewer, 1) == 0;
                    else
                        return false;
                    out.push_back(e);
                    return true;
                }

            public:
                // folds: the u where two roots meet (`SpecialPointsOf`), found with the forks before the junctions are grouped
                PolynomialLines(const Value &value, const Rounding &rounding, const ToV &toV, size_t degree, Across across, double w0, double w1, double u0,
                                double span, bool isPeriodic, size_t n, bool isPoleTouched, const std::vector<double> &folds)
                    : value(value), rounding(rounding), toV(toV), degree(degree), across(across), w0(w0), w1(w1), u0(u0), span(span), isPeriodic(isPeriodic), n(n),
                      isPoleTouched(isPoleTouched), folds(folds) {
                    const double h = span / (double)n;
                    lo = isPeriodic ? u0 : u0 - h;
                    hi = isPeriodic ? u0 + span : u0 + span + h;
                    this->across.middle = 0.5 * (lo + hi);
                }
                bool IsPeriodic() const { return isPeriodic; }
                double Span() const { return span; }
                double Root(double u, const LineRun &run) const {
                    const Breaks b = BreaksAt(u);
                    const size_t count = b.changes.size();
                    const BranchAt end = u == run.from ? run.atFrom : u == run.to ? run.atTo : BranchAt{};
                    const int label = count == run.count ? run.label : count == end.count ? end.label : -1;
                    return label >= 0 && (size_t)label < count ? RootIn(b, (size_t)label) : std::numeric_limits<double>::quiet_NaN();
                }
                // the branches joined across the events into paths: a fold turns one into its pair, the window's end and
                // the range's ends end them, round the face a turn on
                std::optional<std::vector<LinePath>> Paths() const {
                    static Timer finding("planex Shearing events"), lining("planex Shearing lines between events"), locating("planex Shearing bisection to events");
                    std::optional<Region> reg(std::in_place, finding);
                    const std::vector<double> at = EventUs();
                    reg.emplace(lining);
                    std::vector<double> us{lo};
                    for (size_t k = 0; k + 1 < at.size(); ++k)
                        if (at[k + 1] > at[k])
                            us.push_back(0.5 * (at[k] + at[k + 1]));
                    us.push_back(hi);
                    std::vector<Line> lines;
                    for (const double u : us) {
                        const std::optional<Line> line = CleanLine(u);
                        if (!line)
                            return std::nullopt;
                        lines.push_back(*line);
                    }
                    reg.emplace(locating);
                    std::vector<Event> events;
                    for (size_t k = 0; k + 1 < lines.size(); ++k)
                        if (!Located(lines[k], lines[k + 1], events))
                            return std::nullopt;
                    reg.reset();
                    std::sort(events.begin(), events.end(), [](const Event &a, const Event &b) { return a.u < b.u; });
                    // stretches between the boundaries (non-periodic: the range's ends and the events; periodic: the events,
                    // the last stretch a turn on to the first), each with its count of roots
                    const size_t m = events.size();
                    if (isPeriodic && m == 0) {
                        std::vector<LinePath> out;
                        for (size_t k = 0; k < lines.front().roots.size(); ++k)
                            out.push_back({{LineRun{lo, hi, (int)k, false, false, 0.0, 0.0, lines.front().roots.size()}}, true});
                        return out;
                    }
                    const size_t stretches = isPeriodic ? m : m + 1;
                    std::vector<double> left(stretches), right(stretches);
                    std::vector<size_t> count(stretches);
                    for (size_t s = 0; s < stretches; ++s) {
                        left[s] = isPeriodic ? events[s].u : s == 0 ? lo : events[s - 1].u;
                        right[s] = isPeriodic ? (s + 1 < m ? events[s + 1].u : events[0].u + span) : s == m ? hi : events[s].u;
                        count[s] = isPeriodic ? events[s].right : s == 0 ? lines.front().roots.size() : events[s - 1].right;
                    }
                    // an end of a branch (stretch, label, side 0 left 1 right) joined to another end; a fold's v
                    struct End {
                        size_t stretch;
                        size_t label;
                        int side;
                    };
                    struct Link {
                        bool isLinked = false;
                        End to{};
                        bool isFold = false;
                        double v = 0.0;
                        double shift = 0.0;
                    };
                    std::vector<std::vector<std::array<Link, 2>>> links(stretches);
                    for (size_t s = 0; s < stretches; ++s)
                        links[s].resize(count[s]);
                    const auto join = [&](End a, End b, bool isFold, double v, double shift) {
                        links[a.stretch][a.label][a.side] = {true, b, isFold, v, shift};
                        links[b.stretch][b.label][b.side] = {true, a, isFold, v, -shift};
                    };
                    for (size_t k = 0; k < m; ++k) {
                        const Event &e = events[k];
                        const size_t l = isPeriodic ? (k + stretches - 1) % stretches : k, r = isPeriodic ? k : k + 1;
                        const double shift = isPeriodic && k == 0 ? span : 0.0;
                        if (count[l] != e.left || count[r] != e.right)
                            return std::nullopt;
                        if (!e.folds.empty()) {
                            const bool isBorn = e.right > e.left;
                            const size_t at = isBorn ? r : l;
                            const int side = isBorn ? 0 : 1;
                            for (size_t q = 0; q < e.folds.size(); ++q)
                                join({at, e.folds[q], side}, {at, e.folds[q] + 1, side}, true, e.vs[q], 0.0);
                            size_t p = 0, i = 0;
                            for (size_t j = 0; j < std::max(e.left, e.right); ++j) {
                                if (p < e.folds.size() && j >= e.folds[p]) {
                                    if (j == e.folds[p] + 1)
                                        ++p;
                                    continue;
                                }
                                if (isBorn)
                                    join({l, i, 1}, {r, j, 0}, false, 0.0, shift);
                                else
                                    join({l, j, 1}, {r, i, 0}, false, 0.0, shift);
                                ++i;
                            }
                        } else if (e.right > e.left) {
                            for (size_t i = 0; i < e.left; ++i)
                                join({l, i, 1}, {r, e.isBottom ? i + 1 : i, 0}, false, 0.0, shift);
                        } else
                            for (size_t i = 0; i < e.right; ++i)
                                join({l, e.isBottom ? i + 1 : i, 1}, {r, i, 0}, false, 0.0, shift);
                    }
                    // each path from a free end, then the closed ones; a link's shift moves the u on by a turn
                    std::vector<std::vector<bool>> isUsed(stretches);
                    for (size_t s = 0; s < stretches; ++s)
                        isUsed[s].assign(count[s], false);
                    std::vector<LinePath> out;
                    const auto walk = [&](End start) {
                        LinePath path;
                        End at = start;
                        double offset = 0.0;
                        const Link &in = links[start.stretch][start.label][start.side];
                        bool isFoldIn = in.isLinked && in.isFold;
                        double vIn = in.v;
                        BranchAt before = in.isLinked && !in.isFold ? BranchAt{count[in.to.stretch], (int)in.to.label} : BranchAt{};
                        for (;;) {
                            isUsed[at.stretch][at.label] = true;
                            const int exit = 1 - at.side;
                            const Link &next = links[at.stretch][at.label][exit];
                            const double from = (at.side == 0 ? left[at.stretch] : right[at.stretch]) + offset;
                            const double to = (exit == 0 ? left[at.stretch] : right[at.stretch]) + offset;
                            const BranchAt after = next.isLinked && !next.isFold ? BranchAt{count[next.to.stretch], (int)next.to.label} : BranchAt{};
                            path.runs.push_back({from, to, (int)at.label, isFoldIn, next.isLinked && next.isFold, vIn, next.v, count[at.stretch], before, after});
                            if (!next.isLinked)
                                break;
                            offset += next.shift;
                            isFoldIn = next.isFold;
                            vIn = next.v;
                            before = next.isFold ? BranchAt{} : BranchAt{count[at.stretch], (int)at.label};
                            at = next.to;
                            if (at.stretch == start.stretch && at.label == start.label && at.side == start.side) {
                                path.isClosed = true;
                                break;
                            }
                            if (isUsed[at.stretch][at.label])
                                return std::optional<LinePath>();
                        }
                        return std::optional<LinePath>(std::move(path));
                    };
                    for (size_t s = 0; s < stretches; ++s)
                        for (size_t k = 0; k < count[s]; ++k)
                            for (int side : {0, 1})
                                if (!isUsed[s][k] && !links[s][k][side].isLinked) {
                                    const std::optional<LinePath> p = walk({s, k, side});
                                    if (!p)
                                        return std::nullopt;
                                    out.push_back(*p);
                                }
                    for (size_t s = 0; s < stretches; ++s)
                        for (size_t k = 0; k < count[s]; ++k)
                            if (!isUsed[s][k]) {
                                const std::optional<LinePath> p = walk({s, k, 0});
                                if (!p || !p->isClosed)
                                    return std::nullopt;
                                out.push_back(*p);
                            }
                    return out;
                }
        };

        // the cut along the lines from one seed to the next, each point the root of its own line, every point placed to OCC's
        // precision (not where the surfaces cross at a tiny angle)
        template <class Lines, class Placed, class At, class Equation>
        class LineCut {
            private:
                struct Position {
                    size_t seed = none, run = 0;
                    double t = 0.0, u = 0.0;
                };

                const Lines &lines;
                const Placed &placedTo;
                const At &at;
                const Equation &equation;

                // on the run that passes nearest it in the lines' own (u, v): each run's point at the seed's u held to the run's
                // own stretch (it lies on one, but within rounding of a fold or the range's end), its v the fold's own at a fold
                // end (the line there has its two roots as one). Not by the line's root labels nor by how far its u lies past a
                // run first: a seed's u is known to its junction's precision, a rounding past a fold, so the run of the next
                // circle over that holds that u took it (fuzz seeds 4000, 4104, 4040: a plane 1e-7 or 1e-2 into a torus, both
                // seeds on one of its two circles). Not in space either: a seed's copies a turn on (round a face) are one point
                std::optional<std::pair<size_t, Position>> PositionOf(const std::vector<LinePath> &paths, const gp_Pnt2d &seed, size_t index) const {
                    std::optional<std::pair<size_t, Position>> best;
                    double nearest = std::numeric_limits<double>::infinity();
                    for (size_t p = 0; p < paths.size(); ++p)
                        for (size_t r = 0; r < paths[p].runs.size(); ++r) {
                            const LineRun &run = paths[p].runs[r];
                            const double u = Nearest(seed.X(), 0.5 * (run.from + run.to), lines.IsPeriodic() ? lines.Span() : 0.0),
                                         t = (u - run.from) / (run.to - run.from);
                            // t is known to its quotient's rounding only: within it of the run's end it is the end (a seed on a
                            // closed path's seam came out a rounding short of it: a sliver of a stretch before the turn, a span
                            // of no length, its curve refused by OCC, fuzz seed 141)
                            const double rounding = 4.0 * std::numeric_limits<double>::epsilon() * std::max({std::abs(u), std::abs(run.from), std::abs(run.to)}) /
                                                    std::abs(run.to - run.from);
                            const double held = t > 1.0 - rounding ? 1.0 : t < rounding ? 0.0 : t, uHeld = held == 1.0 ? run.to : run.from + (run.to - run.from) * held;
                            const double v = held == 0.0 && run.isFoldFrom ? run.vFrom : held == 1.0 && run.isFoldTo ? run.vTo : lines.Root(uHeld, run);
                            if (!std::isfinite(v))
                                continue;
                            if (const double d = std::sqrt((u - uHeld) * (u - uHeld) + (seed.Y() - v) * (seed.Y() - v)); d < nearest) {
                                nearest = d;
                                best = std::pair<size_t, Position>{p, Position{index, r, held, u}};
                            }
                        }
                    return best;
                }
                // a run from ta to tb of its own (0 to 1), its u moved on by offset; at a fold end u moves with tau squared:
                // the cut turns there like a square root of u, so v is smooth in tau
                struct Stretch {
                    const LineRun *run;
                    double ta, tb, offset;

                    bool IsFoldA() const { return ta == 0.0 && run->isFoldFrom; }
                    bool IsFoldB() const { return tb == 1.0 && run->isFoldTo; }
                    double Length() const { return (tb - ta) * std::abs(run->to - run->from); }
                    double U(double tau) const {
                        const bool a = IsFoldA(), b = IsFoldB();
                        const double g = a && b ? tau * tau * (3.0 - 2.0 * tau) : a ? tau * tau : b ? 1.0 - (1.0 - tau) * (1.0 - tau) : tau;
                        const double t = ta + (tb - ta) * g;
                        return t == 1.0 ? run->to : run->from + (run->to - run->from) * t;
                    }
                };

                // the largest of the last three Chebyshev coefficients of the polynomial through values at the Chebyshev points
                static double Tail(const std::array<double, SeededPiece::degree + 1> &values) {
                    const size_t d = SeededPiece::degree;
                    double tail = 0.0;
                    for (size_t k = d - 2; k <= d; ++k) {
                        double c = 0.0;
                        for (size_t j = 0; j <= d; ++j)
                            c += (j == 0 || j == d ? 0.5 : 1.0) * values[j] * std::cos(std::numbers::pi * (double)(j * k % (2 * d)) / (double)d);
                        tail = std::max(tail, std::abs(2.0 * c / (double)d));
                    }
                    return tail;
                }
                static bool IsAcrossFold(const Stretch &s, double alpha, double beta) { return (alpha == 0.0 && s.IsFoldA()) || (beta == 1.0 && s.IsFoldB()); }
                // a span's (u, v) at the Chebyshev points of tau in [alpha, beta]: along the lines each u's root on its line;
                // next to a fold end across them, v from the span's one end to its other, each u bisected on the equation
                // along that v's line: there two roots meet on a line, each known only to the equation's rounding over its
                // slope along the line, which goes to 0 (fuzz seeds 29, 2029: no span resolved), while the cut crosses the v
                // lines at a simple root. None across where the equation keeps its sign between the two ends' u (v turns on
                // the span: halved)
                std::optional<std::vector<gp_Pnt2d>> PointsOf(const Stretch &s, double alpha, double beta) const {
                    const size_t d = SeededPiece::degree;
                    const auto fraction = [&](size_t j) { return 0.5 * (1.0 - std::cos(std::numbers::pi * (double)j / (double)d)); };
                    const auto vAt = [&](double tau, double u) {
                        return tau == 0.0 && s.IsFoldA() ? s.run->vFrom : tau == 1.0 && s.IsFoldB() ? s.run->vTo : lines.Root(u, *s.run);
                    };
                    std::vector<gp_Pnt2d> uv(d + 1);
                    if (!IsAcrossFold(s, alpha, beta)) {
                        for (size_t j = 0; j <= d; ++j) {
                            const double tau = j == 0 ? alpha : j == d ? beta : alpha + (beta - alpha) * fraction(j);
                            const double u = s.U(tau);
                            uv[j] = gp_Pnt2d(u, vAt(tau, u));
                        }
                        return uv;
                    }
                    const double ua = s.U(alpha), ub = s.U(beta);
                    uv.front() = gp_Pnt2d(ua, vAt(alpha, ua));
                    uv.back() = gp_Pnt2d(ub, vAt(beta, ub));
                    if (!std::isfinite(uv.front().Y()) || !std::isfinite(uv.back().Y()))
                        return uv;
                    const bool isFoldA = alpha == 0.0 && s.IsFoldA();
                    const double uFold = isFoldA ? ua : ub, uOther = isFoldA ? ub : ua;
                    for (size_t j = 1; j < d; ++j) {
                        const double v = uv.front().Y() + (uv.back().Y() - uv.front().Y()) * fraction(j);
                        const auto f = [&](double u) { return equation(u, v); };
                        if ((f(uFold) >= 0.0) == (f(uOther) >= 0.0))
                            return std::nullopt;
                        uv[j] = gp_Pnt2d(Bisected(f, uFold, uOther), v);
                    }
                    return uv;
                }
                // a span: its points, where the polynomials through the coordinate solved for (v along the lines, u across
                // them) and through the 3D point both resolve below a thousandth of OCC's precision; else its two halves,
                // down to 2^-30 of the stretch. False where a point is not placed
                bool Spanned(const Stretch &s, double alpha, double beta, int depth, std::vector<std::vector<gp_Pnt2d>> &out) const {
                    const size_t d = SeededPiece::degree;
                    std::optional<std::vector<gp_Pnt2d>> span = PointsOf(s, alpha, beta);
                    bool isResolved = span.has_value();
                    if (span) {
                        std::array<std::array<double, SeededPiece::degree + 1>, 4> values;
                        double known = 0.0;
                        for (size_t j = 0; j <= d; ++j) {
                            const double u = (*span)[j].X(), v = (*span)[j].Y();
                            if (!std::isfinite(v))
                                return false;
                            const double off = placedTo(u, v);
                            if (!std::isfinite(off))
                                return false;
                            known = std::max(known, off);
                            const gp_XYZ x = at(u, v);
                            (*span)[j].SetX(u + s.offset);
                            values[0][j] = IsAcrossFold(s, alpha, beta) ? u : v;
                            values[1][j] = x.X();
                            values[2][j] = x.Y();
                            values[3][j] = x.Z();
                        }
                        // no polynomial through points known only to their rounding resolves below it: the target the larger
                        // of a thousandth of OCC's precision and twice the worst point's (what a rounding adds to a Chebyshev
                        // coefficient at most)
                        const double target = std::max(1e-3 * Precision::Confusion(), 2.0 * known);
                        for (const auto &c : values)
                            isResolved = isResolved && Tail(c) <= target;
                    }
                    if (isResolved) {
                        out.push_back(std::move(*span));
                        return true;
                    }
                    const double mid = 0.5 * (alpha + beta);
                    return depth < 30 && Spanned(s, alpha, mid, depth + 1, out) && Spanned(s, mid, beta, depth + 1, out);
                }
                // from one seed to the next along the path (round it where the next lies behind); a closed path without
                // seeds from its start round to it. Empty where it lies outside either face, none where a span does not
                // resolve
                template <class Inside>
                std::optional<std::optional<SeededPiece>> Between(const LinePath &path, const Position &from, const Position &to, const std::vector<gp_Pnt2d> &seeds,
                                                                  const Inside &isInside) const {
                    const double shift = path.isClosed ? path.runs.back().to - path.runs.front().from : 0.0;
                    bool isAround = path.isClosed && (to.run < from.run || (to.run == from.run && to.t <= from.t));
                    std::vector<Stretch> stretches;
                    size_t r = from.run;
                    double t = from.t, offset = 0.0;
                    for (;;) {
                        const bool isLast = r == to.run && !isAround;
                        if ((isLast ? to.t : 1.0) > t)
                            stretches.push_back({&path.runs[r], t, isLast ? to.t : 1.0, offset});
                        if (isLast)
                            break;
                        t = 0.0;
                        if (++r == path.runs.size()) {
                            r = 0;
                            offset += shift;
                            isAround = false;
                        }
                    }
                    if (stretches.empty())
                        return std::optional<SeededPiece>();
                    // three points on the piece's longest stretch: one may lie on a seam, which the faces' classifiers count as
                    // their boundary (fuzz seed 44: a loop round the seam, its middle on it); a seed a rounding short of a closed
                    // path's end leaves a sliver before the turn, all its points on the seam (fuzz seed 92: the piece dropped)
                    size_t longest = 0;
                    for (size_t k = 1; k < stretches.size(); ++k)
                        if (stretches[k].Length() > stretches[longest].Length())
                            longest = k;
                    const Stretch &inner = stretches[longest];
                    std::vector<gp_Pnt2d> probes;
                    for (double f : {0.25, 0.5, 0.75}) {
                        const double um = inner.U(f), vm = lines.Root(um, *inner.run);
                        if (!std::isfinite(vm))
                            return std::optional<SeededPiece>();
                        probes.emplace_back(um + inner.offset, vm);
                    }
                    if (!isInside(probes))
                        return std::optional<SeededPiece>();
                    SeededPiece piece{{}, from.seed, to.seed, {}};
                    for (const Stretch &s : stretches)
                        if (!Spanned(s, 0.0, 1.0, 0, piece.spans))
                            return std::nullopt;
                    if (from.seed != none)
                        piece.spans.front().front() = gp_Pnt2d(from.u, seeds[from.seed].Y());
                    // a turn on where the piece went round to reach it (round to its own seed: its end a turn past its start,
                    // fuzz seed 92)
                    if (to.seed != none)
                        piece.spans.back().back() = gp_Pnt2d(to.u + offset, seeds[to.seed].Y());
                    piece.uv.push_back(piece.spans.front().front());
                    for (const std::vector<gp_Pnt2d> &span : piece.spans)
                        piece.uv.insert(piece.uv.end(), span.begin() + 1, span.end());
                    return std::optional<SeededPiece>(std::move(piece));
                }

            public:
                LineCut(const Lines &lines, const Placed &placedTo, const At &at, const Equation &equation)
                    : lines(lines), placedTo(placedTo), at(at), equation(equation) {}

                template <class Inside>
                std::optional<std::vector<SeededPiece>> Pieces(const std::vector<gp_Pnt2d> &seeds, const Inside &isInside) const {
                    static Timer lining("planex Shearing lines"), spanning("planex Shearing spans");
                    std::optional<std::vector<LinePath>> paths;
                    {
                        Region reg(lining);
                        paths = lines.Paths();
                    }
                    if (!paths)
                        return std::nullopt;
                    Region reg(spanning);
                    // no cut: its junctions are touches (an edge touching the other face), left out
                    if (paths->empty())
                        return std::vector<SeededPiece>{};
                    std::vector<std::vector<Position>> on(paths->size());
                    for (size_t k = 0; k < seeds.size(); ++k) {
                        const std::optional<std::pair<size_t, Position>> at = PositionOf(*paths, seeds[k], k);
                        if (!at)
                            return std::nullopt;
                        on[at->first].push_back(at->second);
                    }
                    std::vector<SeededPiece> out;
                    for (size_t p = 0; p < paths->size(); ++p) {
                        const LinePath &path = (*paths)[p];
                        std::vector<Position> &at = on[p];
                        std::sort(at.begin(), at.end(), [](const Position &a, const Position &b) { return a.run < b.run || (a.run == b.run && a.t < b.t); });
                        // a loop between folds with no seed touches no outline and no pierce (the user's second case, a dip):
                        // its folds are its seeds, a piece from each to the next with a corner at each (one closed edge round a
                        // seam lost the face's corner there in the curved split, fuzz seed 44). A turn round the face without
                        // a seed: one closed piece from its start
                        if (at.empty() && path.isClosed && path.runs.back().to == path.runs.front().from) {
                            for (size_t r = 0; r < path.runs.size(); ++r)
                                if (path.runs[r].isFoldFrom)
                                    at.push_back({none, r, 0.0, path.runs[r].from});
                        } else if (at.empty() && path.isClosed)
                            at.push_back({none, 0, 0.0, path.runs.front().from});
                        const size_t count = path.isClosed ? at.size() : at.empty() ? 0 : at.size() - 1;
                        for (size_t k = 0; k < count; ++k) {
                            const std::optional<std::optional<SeededPiece>> piece = Between(path, at[k], at[(k + 1) % at.size()], seeds, isInside);
                            if (!piece)
                                return std::nullopt;
                            if (*piece)
                                out.push_back(std::move(**piece));
                        }
                    }
                    return out;
                }
        };

    }

    // a sphere's axis may point anywhere through its centre: along the line to the other surface's centre, a plane's
    // normal, or an axis through it, the cut is a circle about that axis, a line of one v in (u, v), away from the poles
    std::optional<gp_Dir> CommonAxis(const gp_Sphere &a, const BRepAdaptor_Surface &b) {
        const gp_Pnt c = a.Location();
        const double near = 1e-12 * (a.Radius() + c.XYZ().Modulus());
        switch (b.GetType()) {
            case GeomAbs_Plane:
                return b.Plane().Axis().Direction();
            case GeomAbs_Sphere: {
                const gp_Vec d(c, b.Sphere().Location());
                return d.Magnitude() > near ? std::optional<gp_Dir>(d) : std::nullopt;
            }
            case GeomAbs_Cylinder:
                return gp_Lin(b.Cylinder().Axis()).Distance(c) <= near ? std::optional(b.Cylinder().Axis().Direction()) : std::nullopt;
            case GeomAbs_Cone:
                return gp_Lin(b.Cone().Axis()).Distance(c) <= near ? std::optional(b.Cone().Axis().Direction()) : std::nullopt;
            case GeomAbs_Torus:
                return gp_Lin(b.Torus().Axis()).Distance(c) <= near ? std::optional(b.Torus().Axis().Direction()) : std::nullopt;
            default:
                return std::nullopt;
        }
    }

    gp_XYZ FlattenedCut::Local(double u, double v) const {
        switch (kind) {
            case GeomAbs_Plane:
                return ElSLib::PlaneValue(u, v, frame).XYZ();
            case GeomAbs_Cylinder:
                return ElSLib::CylinderValue(u, v, frame, r1).XYZ();
            case GeomAbs_Cone:
                return ElSLib::ConeValue(u, v, frame, r1, r2).XYZ();
            case GeomAbs_Sphere:
                return ElSLib::SphereValue(u, v, frame, r1).XYZ();
            default:
                return ElSLib::TorusValue(u, v, frame, r1, r2).XYZ();
        }
    }

    // to first order: the other's equation (less the flat one's) over its gradient's length
    double FlattenedCut::DistanceToOther(double u, double v) const {
        const gp_XYZ p = Local(u, v);
        if (torus) {
            const gp_XYZ q = p - toTorus, a = torus->Axis().Direction().XYZ();
            const double h = q.Dot(a), rho = std::sqrt(std::max(0.0, q.SquareModulus() - h * h)) - torus->MajorRadius();
            return std::sqrt(rho * rho + h * h) - torus->MinorRadius();
        }
        const double g = cut.Value(p), n = other.Gradient(p).Modulus();
        return n > 0.0 ? g / n : g;
    }

    // where both faces are of one kind the other's equation less the flat one's, which is 0 on it: nearly equal surfaces then
    // leave only their small differences (the difference form)
    std::optional<FlattenedCut> FlattenedCut::Of(const TopoDS_Face &flat, const TopoDS_Face &with, size_t cells) {
        const Handle(BRepAdaptor_Surface) own = new BRepAdaptor_Surface(flat);
        const BRepAdaptor_Surface &a = *own;
        const Handle(BRepAdaptor_Surface) other = new BRepAdaptor_Surface(with);
        const BRepAdaptor_Surface &b = *other;
        if (IsFlattenedBefore(b, a))
            return Of(with, flat, cells);
        std::optional<Placed> placed = PlacedOf(a);
        if (!placed)
            return std::nullopt;
        std::optional<gp_Ax3> turned;
        if (a.GetType() == GeomAbs_Sphere && b.GetType() == GeomAbs_Cone)
            turned = ApexFrame(a.Sphere(), b.Cone().Apex());
        else if (const std::optional<gp_Dir> axis = a.GetType() == GeomAbs_Sphere ? CommonAxis(a.Sphere(), b) : std::nullopt)
            turned = gp_Ax3(a.Sphere().Location(), *axis);
        if (turned)
            placed->frame = *turned;
        // a plane's lines across its cut: its frame's X along the cut (the face's own X may run along it: box faces at right
        // angles, the lines then all along the cut)
        const std::optional<gp_Dir> along = a.GetType() == GeomAbs_Plane ? CutDirection(a.Plane(), b) : std::nullopt;
        if (along)
            placed->frame = gp_Ax3(a.Plane().Location(), a.Plane().Axis().Direction(), *along);
        const gp_XYZ origin = placed->frame.Location().XYZ();
        const std::optional<Quadric> qb =
            b.GetType() == GeomAbs_Cone && a.GetType() != GeomAbs_Cone ? std::optional<Quadric>(ConeAboutApex(b.Cone(), origin)) : QuadricOf(b, origin);
        if (!qb && b.GetType() != GeomAbs_Torus)
            return std::nullopt;
        const std::optional<Quadric> qa = a.GetType() == b.GetType() ? QuadricOf(a, origin) : std::nullopt;
        FlattenedCut c;
        c.kind = a.GetType();
        c.frame = placed->frame;
        c.frame.SetLocation(gp::Origin());
        c.origin = origin;
        c.r1 = placed->r1;
        c.r2 = placed->r2;
        if (qb) {
            c.other = *qb;
            c.cut = qa ? qb->Minus(*qa) : *qb;
            c.isDifference = qa.has_value();
        } else {
            c.torus = b.Torus();
            c.toTorus = b.Torus().Location().XYZ() - origin;
        }
        c.with = other;
        c.flatOwn = own;
        c.flatFace = flat;
        c.withFace = with;
        c.isTurned = turned.has_value() || along.has_value();
        // turned, the face's own bounds no longer apply: the whole sphere, the imprint keeps what lies on the face; a plane
        // its box's corners in the frame
        if (turned) {
            c.u0 = 0.0;
            c.u1 = 2.0 * std::numbers::pi;
            c.v0 = -0.5 * std::numbers::pi;
            c.v1 = 0.5 * std::numbers::pi;
        } else if (along) {
            Bnd_Box box;
            BRepBndLib::Add(flat, box);
            double x0, y0, z0, x1, y1, z1;
            box.Get(x0, y0, z0, x1, y1, z1);
            c.u0 = c.v0 = std::numeric_limits<double>::infinity();
            c.u1 = c.v1 = -std::numeric_limits<double>::infinity();
            for (int k = 0; k < 8; ++k) {
                const gp_Pnt2d uv = c.ParametersOf(gp_Pnt(k & 1 ? x1 : x0, k & 2 ? y1 : y0, k & 4 ? z1 : z0));
                c.u0 = std::min(c.u0, uv.X());
                c.u1 = std::max(c.u1, uv.X());
                c.v0 = std::min(c.v0, uv.Y());
                c.v1 = std::max(c.v1, uv.Y());
            }
        } else
            BRepTools::UVBounds(flat, c.u0, c.u1, c.v0, c.v1);
        c.nu = c.nv = cells;
        if (c.IsRuled())
            return c;
        c.values.resize((cells + 1) * (cells + 1));
        for (size_t n = 0; n < c.values.size(); ++n) {
            const gp_Pnt2d p = c.At(n);
            c.values[n] = c.DistanceToOther(p.X(), p.Y());
        }
        return c;
    }

    gp_Pnt2d FlattenedCut::Crossing(size_t edge) const {
        const auto [m, n] = Ends(edge);
        gp_XY lo = At(m).XY(), hi = At(n).XY();
        const bool isLoAbove = IsAbove(m);
        for (int k = 0; k < halvings; ++k) {
            const gp_XY mid = (lo + hi) * 0.5;
            ((DistanceToOther(mid.X(), mid.Y()) >= 0.0) == isLoAbove ? lo : hi) = mid;
        }
        return gp_Pnt2d((lo + hi) * 0.5);
    }

    // marching squares; a saddle (all four edges crossed) split as its centre's sign says
    std::vector<std::array<size_t, 2>> FlattenedCut::Segments() const {
        std::vector<std::array<size_t, 2>> out;
        for (size_t j = 0; j < nv; ++j)
            for (size_t i = 0; i < nu; ++i) {
                const std::array<size_t, 4> corner{Node(i, j), Node(i + 1, j), Node(i + 1, j + 1), Node(i, j + 1)};
                // edge e runs from corner e to corner e + 1, counterclockwise from the bottom
                const std::array<size_t, 4> edge{2 * corner[0], 2 * corner[1] + 1, 2 * corner[3], 2 * corner[0] + 1};
                std::array<size_t, 4> crossed{};
                size_t count = 0;
                for (size_t e = 0; e < 4; ++e)
                    if (IsAbove(corner[e]) != IsAbove(corner[(e + 1) % 4]))
                        crossed[count++] = edge[e];
                if (count == 2) {
                    out.push_back({crossed[0], crossed[1]});
                    continue;
                }
                if (count != 4)
                    continue;
                const gp_XY centre = (At(corner[0]).XY() + At(corner[2]).XY()) * 0.5;
                if ((DistanceToOther(centre.X(), centre.Y()) >= 0.0) == IsAbove(corner[0])) {
                    out.push_back({edge[0], edge[1]});
                    out.push_back({edge[2], edge[3]});
                } else {
                    out.push_back({edge[3], edge[0]});
                    out.push_back({edge[1], edge[2]});
                }
            }
        return out;
    }

    // a closed curve repeats its first point at its end
    std::vector<std::vector<gp_Pnt2d>> FlattenedCut::Traced() const {
        const std::vector<std::array<size_t, 2>> segments = Segments();
        std::vector<std::array<size_t, 2>> through(2 * values.size(), {none, none});
        for (size_t s = 0; s < segments.size(); ++s)
            for (size_t e : segments[s])
                (through[e][0] == none ? through[e][0] : through[e][1]) = s;
        std::vector<bool> isUsed(segments.size(), false);
        std::vector<std::vector<gp_Pnt2d>> out;
        const auto chain = [&](size_t s, size_t edge) {
            std::vector<gp_Pnt2d> line{Crossing(edge)};
            while (s != none && !isUsed[s]) {
                isUsed[s] = true;
                edge = segments[s][0] == edge ? segments[s][1] : segments[s][0];
                line.push_back(Crossing(edge));
                s = through[edge][0] == s ? through[edge][1] : through[edge][0];
            }
            out.push_back(std::move(line));
        };
        for (size_t s = 0; s < segments.size(); ++s)
            for (size_t e : segments[s])
                if (!isUsed[s] && through[e][1] == none)
                    chain(s, e);
        for (size_t s = 0; s < segments.size(); ++s)
            if (!isUsed[s])
                chain(s, segments[s][0]);
        return out;
    }

    // the same sign half a cell to either side all along: a tangent contact, which a zero counted as above traces as a curve
    bool FlattenedCut::IsTouch(const std::vector<gp_Pnt2d> &curve) const {
        const double hu = (u1 - u0) / (double)nu, hv = (v1 - v0) / (double)nv;
        for (size_t k = 0; k + 1 < curve.size(); ++k) {
            const gp_XY t((curve[k + 1].X() - curve[k].X()) / hu, (curve[k + 1].Y() - curve[k].Y()) / hv);
            const double length = t.Modulus();
            if (length == 0.0)
                continue;
            const gp_XY mid = (curve[k].XY() + curve[k + 1].XY()) * 0.5, side(-t.Y() / length * hu * 0.5, t.X() / length * hv * 0.5);
            const gp_XY a = mid + side, b = mid - side;
            if ((DistanceToOther(a.X(), a.Y()) > 0.0) != (DistanceToOther(b.X(), b.Y()) > 0.0))
                return false;
        }
        return true;
    }

    // a curve with no point inside both faces cuts nothing (two caps' planes meet in a line that only touches both discs, OCC
    // 1767); each face's own parameters, also where the flat one is turned, within each face's period (fuzz seed 3000)
    bool FlattenedCut::IsOnBothFaces(const std::vector<gp_Pnt2d> &curve) const {
        BRepTopAdaptor_FClass2d inFlat(flatFace, Precision::PConfusion()), inWith(withFace, Precision::PConfusion());
        for (const gp_Pnt2d &p : curve) {
            const gp_Pnt x(Point(p.X(), p.Y()));
            if (inFlat.Perform(FootOn(*flatOwn, x)) == TopAbs_IN && inWith.Perform(FootOn(*with, x)) == TopAbs_IN)
                return true;
        }
        return false;
    }

    // a ruling's quadratic differentiated by u: a point of a surface about an axis turns about it, a plane's moves along
    // its X
    Quadratic FlattenedCut::AcrossRulings(double u) const {
        const gp_XYZ p = Local(u, 0.0), d = Local(u, 1.0) - p, z = frame.Direction().XYZ();
        const gp_XYZ pu = kind == GeomAbs_Plane ? frame.XDirection().XYZ() : z.Crossed(p), du = kind == GeomAbs_Plane ? gp_XYZ() : z.Crossed(d);
        const gp_XYZ dq = d.Multiplied(cut.q);
        return {2.0 * du.Dot(dq), 2.0 * (pu.Dot(dq) + (p - cut.c).Dot(du.Multiplied(cut.q)) + cut.b.Dot(du)), cut.Gradient(p).Dot(pu)};
    }

    // a ruled face's cut lies at (u, v) to the rounding of the other's equation over its slope along the flat face (along
    // the ruling and across the rulings, by length). Where the two surfaces are nearly tangent (about a crossing of two
    // branches of the cut) that is beyond OCC's precision, and they lie within it of each other well beyond the point
    double FlattenedCut::PlacedTo(double u, double v) const {
        // against a torus: its equation's rounding over its slope along the face, by length along the ruling and across
        if (torus && (kind == GeomAbs_Plane || kind == GeomAbs_Cylinder || kind == GeomAbs_Cone)) {
            const gp_XYZ p = Local(u, 0.0), d = Local(u, 1.0) - p, x = p + d * v, g = TorusGradient(x), z = frame.Direction().XYZ();
            const gp_XYZ across = kind == GeomAbs_Plane ? frame.XDirection().XYZ() : z.Crossed(p) + z.Crossed(d) * v;
            const double along = g.Dot(d) / d.Modulus(), aside = across.Modulus() > 0.0 ? g.Dot(across) / across.Modulus() : 0.0;
            return TorusRounding(x) / std::sqrt(along * along + aside * aside);
        }
        // a sphere: the other's equation's rounding over its slope in the sphere's tangent plane
        if (kind == GeomAbs_Sphere) {
            const gp_XYZ x = Local(u, v), n = x / x.Modulus(), g = torus ? TorusGradient(x) : cut.Gradient(x);
            return (torus ? TorusRounding(x) : QuadricRounding(x)) / (g - n * g.Dot(n)).Modulus();
        }
        // a torus against a torus or a mirror plane: the same in the flat torus's tangent plane, its normal from the tube's
        // centre circle
        if (kind == GeomAbs_Torus) {
            const gp_XYZ x = Local(u, v), z = frame.Direction().XYZ(), n = (x - (x - z * x.Dot(z)).Normalized() * r1).Normalized();
            const gp_XYZ g = torus ? TorusGradient(x) : cut.Gradient(x);
            return (torus ? TorusRounding(x) : QuadricRounding(x)) / (g - n * g.Dot(n)).Modulus();
        }
        if (!IsRuled())
            return 0.0;
        const gp_XYZ p = Local(u, 0.0);
        const Quadratic q = cut.Along(p, Local(u, 1.0) - p);
        const double alongRuling = 2.0 * q.a * v + q.b;
        const double acrossRulings = AcrossRulings(u).At(v) / (kind == GeomAbs_Plane ? 1.0 : frame.Direction().XYZ().Crossed(Local(u, v)).Modulus());
        return q.AtRounding(v) / std::sqrt(alongRuling * alongRuling + acrossRulings * acrossRulings);
    }

    bool FlattenedCut::IsPlaced(double u, double v) const { return PlacedTo(u, v) <= Precision::Confusion(); }

    bool FlattenedCut::IsRuled() const { return !torus && (kind == GeomAbs_Plane || kind == GeomAbs_Cylinder || kind == GeomAbs_Cone); }

    // a cylinder against a surface the same all along each ruling (a cylinder on a parallel axis), a cone against a plane
    // some ruling crosses within 45 degrees, a torus against a plane within 45 degrees of its axis (planes of a pencil or a
    // mirror pair through the axis): the face's own lines run along the cut
    bool FlattenedCut::IsAcrossCircles() const {
        if (torus)
            return false;
        switch (kind) {
            case GeomAbs_Cylinder: {
                const gp_XYZ p = Local(u0, 0.0);
                const Quadratic q = cut.Along(p, Local(u0, 1.0) - p);
                return std::abs(q.a) <= q.errA && std::abs(q.b) <= q.errB;
            }
            case GeomAbs_Cone:
                return cut.IsPlane() && ShallowestRuling(gp_Pln(gp::Origin(), gp_Dir(cut.b)), *flatOwn) < std::sqrt(0.5);
            case GeomAbs_Torus:
                return cut.IsPlane() && std::abs(gp_Dir(cut.b).XYZ().Dot(frame.Direction().XYZ())) < std::sqrt(0.5);
            default:
                return false;
        }
    }

    // a torus turned about its centre (centre and radii kept bit for bit): its two mirror planes, each the difference of two
    // planes through the centre along the axes, so that it keeps their rounding (a turn of 1e-8 leaves its normal known to
    // their rounding over 1e-8)
    std::optional<std::array<Quadric, 2>> FlattenedCut::PlanePair() const {
        if (kind == GeomAbs_Torus && torus) {
            if (toTorus.SquareModulus() != 0.0 || torus->MajorRadius() != r1 || torus->MinorRadius() != r2)
                return std::nullopt;
            const gp_XYZ za = frame.Direction().XYZ(), zb = torus->Axis().Direction().XYZ();
            return std::array<Quadric, 2>{PlaneQuadric(zb, 0.0).Minus(PlaneQuadric(za, 0.0)), PlaneQuadric(zb, 0.0).Minus(PlaneQuadric(za.Reversed(), 0.0))};
        }
        if (!isDifference || (kind != GeomAbs_Cylinder && kind != GeomAbs_Cone))
            return std::nullopt;
        return cut.CrossingPlanes();
    }

    FlattenedCut FlattenedCut::OnPlane(const Quadric &plane) const {
        FlattenedCut c = *this;
        c.cut = plane;
        c.other = plane;
        c.isDifference = false;
        c.torus.reset();
        return c;
    }

    std::vector<gp_Pnt> FlattenedCut::Forks(const std::array<Quadric, 2> &planes) const {
        // a torus's mirror planes meet in a line through its centre across both axes: on its equator, at R - r and R + r
        // either side
        if (kind == GeomAbs_Torus) {
            const gp_XYZ d = planes[0].b.Crossed(planes[1].b).Normalized();
            std::vector<gp_Pnt> out;
            for (const double at : {r1 + r2, r1 - r2, r2 - r1, -r1 - r2})
                out.emplace_back(origin + d * at);
            return out;
        }
        const gp_XYZ n0 = planes[0].b * 2.0, n1 = planes[1].b * 2.0, d = n0.Crossed(n1);
        const double a00 = n0.Dot(n0), a01 = n0.Dot(n1), a11 = n1.Dot(n1), det = a00 * a11 - a01 * a01;
        const double s = (-planes[0].k * a11 + planes[1].k * a01) / det, t = (-planes[1].k * a00 + planes[0].k * a01) / det;
        const gp_XYZ p = n0 * s + n1 * t;
        const Quadratic q = other.Minus(cut).Along(p, d);
        std::vector<gp_Pnt> out;
        if (q.Discriminant() < 0.0)
            return out;
        for (const double r : q.Roots())
            if (std::isfinite(r))
                out.emplace_back(origin + p + d * r);
        return out;
    }

    // a ruled face's point P(u) + v D(u) turns the other's equation into a quadratic in v (Levin's method; OCC's
    // IntAna_IntQuadQuad has the same form for a cylinder or cone), its coefficients from the difference form
    std::vector<std::vector<gp_Pnt2d>> FlattenedCut::RuledTraced(std::vector<gp_Pnt2d> &touches) const {
        const auto along = [&](double u) {
            const gp_XYZ p = Local(u, 0.0);
            return cut.Along(p, Local(u, 1.0) - p);
        };
        // where two branches of the cut cross, the two surfaces touch: the other's equation on the flat face is stationary
        // there, along the ruling (half way between the two crossings) and across the rulings. The crossing's u is found to
        // the discriminant's rounding only, and half way between the two crossings at that u is off a branch that crosses
        // the rulings slowly as far as the other, nearly along the ruling, climbs there (two cylinders turned by 1e-4:
        // 8e-6, fuzz seed 126); the v stationary across the rulings is on both
        const auto node = [&](double u) {
            const Quadratic q = along(u);
            return NearestRoot(AcrossRulings(u), -0.5 * q.b / q.a);
        };
        const auto isPlaced = [&](double u, double v) { return IsPlaced(u, v); };
        const bool isPeriodic = kind != GeomAbs_Plane && u1 - u0 >= 2.0 * std::numbers::pi - 1e-9;
        return RuledTracer(along, node, isPlaced, u0, u1, v0, v1, isPeriodic, 4 * nu).Pieces(touches);
    }

    // over the flat face's whole range, also where they leave either face: a junction lies on one of them
    std::vector<std::vector<gp_Pnt2d>> FlattenedCut::Traces() const {
        std::vector<std::vector<gp_Pnt2d>> out;
        std::vector<gp_Pnt2d> touches;
        for (std::vector<gp_Pnt2d> &c : IsRuled() ? RuledTraced(touches) : Traced())
            if (IsRuled() || !IsTouch(c))
                out.push_back(std::move(c));
        return out;
    }

    std::vector<std::vector<gp_Pnt2d>> FlattenedCut::Curves() const {
        std::vector<std::vector<gp_Pnt2d>> out;
        for (std::vector<gp_Pnt2d> &c : Traces())
            if (IsOnBothFaces(c))
                out.push_back(std::move(c));
        return out;
    }

    FlattenedCut::Lines FlattenedCut::LinesOf() const {
        const double turn = 2.0 * std::numbers::pi;
        Lines l;
        if (IsAcrossCircles()) {
            const double margin = (u1 - u0) / (double)nu;
            const bool isTube = kind == GeomAbs_Torus && v1 - v0 >= turn - 1e-9;
            l.kind = Lines::Kind::circles;
            l.degree = 8;
            l.acrossDegree = kind == GeomAbs_Torus ? 8 : 2;
            l.isAcrossAngle = kind == GeomAbs_Torus;
            l.c = 0.5 * (u0 + u1);
            l.w0 = std::tan(0.25 * (u0 - margin - l.c));
            l.w1 = std::tan(0.25 * (u1 + margin - l.c));
            l.first = v0;
            l.span = isTube ? turn : v1 - v0;
            l.isPeriodic = isTube;
            l.n = 4 * nv;
            return l;
        }
        if (IsRuled())
            return l;
        l.first = u0;
        l.isPeriodic = kind != GeomAbs_Plane && u1 - u0 >= turn - 1e-9;
        l.span = l.isPeriodic ? turn : u1 - u0;
        l.n = 4 * nu;
        if (torus && (kind == GeomAbs_Plane || kind == GeomAbs_Cylinder || kind == GeomAbs_Cone)) {
            const double margin = (v1 - v0) / (double)nv;
            l.kind = Lines::Kind::ruledTorus;
            l.degree = 4;
            l.acrossDegree = kind == GeomAbs_Plane ? 4 : 16;
            l.isAcrossAngle = kind != GeomAbs_Plane;
            l.w0 = v0 - margin;
            l.w1 = v1 + margin;
        } else if (kind == GeomAbs_Sphere) {
            const double margin = (std::tan(0.5 * v1) - std::tan(0.5 * v0)) / (double)nv;
            l.kind = Lines::Kind::sphere;
            l.degree = torus ? 8 : 4;
            l.acrossDegree = torus ? 16 : 8;
            l.isAcrossAngle = true;
            l.w0 = std::max(-1.0, std::tan(0.5 * v0) - margin);
            l.w1 = std::min(1.0, std::tan(0.5 * v1) + margin);
        } else if (kind == GeomAbs_Torus) {
            const double margin = (v1 - v0) / (double)nv;
            l.kind = Lines::Kind::torus;
            l.degree = 16;
            l.acrossDegree = torus ? 16 : 8;
            l.isAcrossAngle = true;
            l.c = 0.5 * (v0 + v1);
            l.w0 = std::tan(0.25 * (v0 - margin - l.c));
            l.w1 = std::tan(0.25 * (v1 + margin - l.c));
        }
        return l;
    }

    double FlattenedCut::LineV(const Lines &l, double t) const {
        switch (l.kind) {
            case Lines::Kind::sphere:
                return 2.0 * std::atan(t);
            case Lines::Kind::ruledTorus:
                return t;
            default:
                return l.c + 4.0 * std::atan(t);
        }
    }

    // the lift (1 + t^2)^(degree / 2), a rational parametrisation's denominator, so that the other's equation along a line
    // is a polynomial of the line's degree in t; along a ruling of a ruled face against a torus it is one as it stands
    FlattenedCut::LinePoint FlattenedCut::LinePointOf(const Lines &l, double across, double t) const {
        LinePoint p{l.kind == Lines::Kind::circles ? Local(LineV(l, t), across) : Local(across, LineV(l, t))};
        for (size_t k = 0; l.kind != Lines::Kind::ruledTorus && k < l.degree / 2; ++k)
            p.lift *= 1.0 + t * t;
        return p;
    }

    double FlattenedCut::LineValue(const Lines &l, double across, double t) const {
        const LinePoint p = LinePointOf(l, across, t);
        return (torus ? TorusEquation(p.x) : cut.Value(p.x)) * p.lift;
    }

    double FlattenedCut::LineRounding(const Lines &l, double across, double t) const {
        const LinePoint p = LinePointOf(l, across, t);
        return (torus ? TorusRounding(p.x) : QuadricRounding(p.x)) * p.lift;
    }

    // to first order what the equation along a line takes a point OCC's precision off the other surface: the other's own
    // gradient there (where the equation is the difference form as well)
    double FlattenedCut::LineTolerance(const Lines &l, double across, double t) const {
        const LinePoint p = LinePointOf(l, across, t);
        return Precision::Confusion() * (torus ? TorusGradient(p.x) : other.Gradient(p.x)).Modulus() * p.lift;
    }

    // the single combined search: the folds and the points of the cut where the faces' normals are parallel in one pass of the
    // box search, in the line machine's own variables (across the lines s, along them t, the equation times its lifts a
    // polynomial of known degree in both; on the cut its parallel-normal points those of the bare equation). A point of the
    // cut a fork where the Hessian's determinant is below 0 (a saddle: two branches crossing), else a touch (an extremum).
    // No fold where the equation is 0 within its rounding (a touch) or its slope across is (the count the
    // same all across); no parallel-normal point of the cut where the equation keeps one sign, is 0 within its rounding, or
    // is constant along either variable within its rounding (its zeros then lines along it, none crossing: fuzz seed 133).
    // A ruled face against a quadric: along each ruling a quadratic, its parallel-normal points of the cut the discriminant's
    // double zeros (F = F_v = 0 its double root, and there F_u = 0 as D' = 0), at v = -b / 2a, in closed form. None where
    // the points are not isolated
    std::optional<SpecialPoints> FlattenedCut::SpecialPointsOf() const {
        static Timer finding("planex Shearing special points");
        Region reg(finding);
        const Lines l = LinesOf();
        const auto fold = [](const Bounded &f) { return std::array{f, f.AlongX()}; };
        const auto isClearOfFolds = [](const Bounded &f) { return f.IsZero() || f.AlongS().IsZero(); };
        const auto slopes = [](const Bounded &f) { return std::array{f.AlongS(), f.AlongX()}; };
        const auto isClearOfPoints = [](const Bounded &f) { return f.Values().IsOfOneSign() || f.IsZero() || f.AlongS().IsZero() || f.AlongX().IsZero(); };
        SpecialPoints out;
        if (l.kind == Lines::Kind::none) {
            const double turn = 2.0 * std::numbers::pi;
            const bool isPeriodic = kind != GeomAbs_Plane && u1 - u0 >= turn - 1e-9;
            const double span = isPeriodic ? turn : u1 - u0, h = span / (double)(4 * nu);
            const auto along = [&](double u) {
                const gp_XYZ p = Local(u, 0.0);
                return cut.Along(p, Local(u, 1.0) - p);
            };
            const Across across{kind == GeomAbs_Plane ? (size_t)2 : kind == GeomAbs_Cylinder ? (size_t)8 : (size_t)16, kind != GeomAbs_Plane, u0 + 0.5 * span};
            for (const auto &[u, isFork] : DiscriminantOf(along, across, u0 - h, u0 + span + h).doubled) {
                const Quadratic q = along(u);
                const double v = -0.5 * q.b / q.a;
                if (!(v >= v0 && v <= v1) || (isPeriodic ? u < u0 || u >= u0 + span : u < u0 || u > u1))
                    continue;
                (isFork ? out.forks : out.touches).emplace_back(Point(u, v));
            }
            return out;
        }
        const double h = l.span / (double)l.n, lo = l.isPeriodic ? l.first : l.first - h, hi = l.isPeriodic ? l.first + l.span : l.first + l.span + h;
        const auto value = [&](double s, double t) { return LineValue(l, s, t); };
        const auto rounding = [&](double s, double t) { return LineRounding(l, s, t); };
        const auto tolerance = [&](double s, double t) { return LineTolerance(l, s, t); };
        const auto found = PolynomialBox(value, rounding, tolerance, Across{l.acrossDegree, l.isAcrossAngle, 0.5 * (lo + hi)}, Across{l.degree, false}, lo, hi, l.w0, l.w1)
                               .SolvedTogether(fold, isClearOfFolds, slopes, isClearOfPoints);
        if (!found)
            return std::nullopt;
        for (const auto &p : (*found)[0])
            out.folds.push_back(p.u);
        for (const auto &p : (*found)[1])
            if (std::abs(value(p.u, p.v)) <= rounding(p.u, p.v)) {
                const double v = LineV(l, p.v);
                (p.det < 0.0 ? out.forks : out.touches).emplace_back(l.kind == Lines::Kind::circles ? Point(v, p.u) : Point(p.u, v));
            }
        return out;
    }

    // none where the pair has no lines of known degree or the cut is not clean (the traced pieces then)
    SeededCut FlattenedCut::SeededPieces(const std::vector<gp_Pnt2d> &seeds, const std::vector<double> &folds) const {
        const auto isInside = [&](const std::vector<gp_Pnt2d> &probes) { return IsOnBothFaces(probes); };
        // a point is taken where it lies within OCC's precision of the other surface, however poorly its place along the
        // face is known (in a band its placement is then only the noise the spans' polynomials are tested against)
        std::optional<gp_Pnt> unplacedAt;
        const auto placedTo = [&](double u, double v) {
            const double off = PlacedTo(u, v);
            if (std::isfinite(off) && std::abs(DistanceToOther(u, v)) <= Precision::Confusion())
                return off;
            if (!unplacedAt)
                unplacedAt = gp_Pnt(Point(u, v));
            return std::numeric_limits<double>::infinity();
        };
        const auto at = [&](double u, double v) { return Point(u, v); };
        const bool isPeriodic = kind != GeomAbs_Plane && u1 - u0 >= 2.0 * std::numbers::pi - 1e-9;
        const double span = isPeriodic ? 2.0 * std::numbers::pi : u1 - u0;
        // where the face's own lines run along the cut its circles about its axis cross it (`IsAcrossCircles`). Along a
        // circle u = c + 4 atan(t) about the middle c of the face's u, the other's equation times (1 + t^2)^4 a polynomial
        // of degree 8 in t (a quarter angle: a whole turn within |t| < 1); the circles the lines, (u, v) swapped for them
        // and back for the pieces, round a whole tube periodic; round the face each seed also a turn on where that lies in
        // the window, a piece taken in the turn from u0 its middle lies in (as a torus's tube circles)
        if (IsAcrossCircles()) {
            const double c = 0.5 * (u0 + u1), margin = (u1 - u0) / (double)nu, turn = 2.0 * std::numbers::pi;
            const bool isRound = u1 - u0 >= turn - 1e-9;
            const Lines l = LinesOf();
            const auto toU = [&](double t) { return LineV(l, t); };
            const auto value = [&](double v, double t) { return LineValue(l, v, t); };
            const auto rounding = [&](double v, double t) { return LineRounding(l, v, t); };
            const PolynomialLines circles(value, rounding, toU, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n,
                                          false, folds);
            const auto placedToAcross = [&](double v, double u) { return placedTo(u, v); };
            const auto atAcross = [&](double v, double u) { return Point(u, v); };
            const auto equationAcross = [&](double v, double u) { return cut.Value(Local(u, v)); };
            std::vector<gp_Pnt2d> placed;
            std::vector<size_t> sourceOf;
            for (size_t k = 0; k < seeds.size(); ++k) {
                const double u = Nearest(seeds[k].X(), c, turn);
                for (const double shift : {0.0, -turn, turn})
                    if (shift == 0.0 || (isRound && u + shift >= u0 - margin && u + shift <= u1 + margin)) {
                        placed.emplace_back(seeds[k].Y(), u + shift);
                        sourceOf.push_back(k);
                    }
            }
            const auto isOnce = [&](const std::vector<gp_Pnt2d> &probes) {
                std::vector<gp_Pnt2d> uv;
                for (const gp_Pnt2d &p : probes)
                    uv.emplace_back(p.Y(), p.X());
                return (!isRound || (probes[1].Y() >= u0 && probes[1].Y() < u0 + turn)) && IsOnBothFaces(uv);
            };
            std::optional<std::vector<SeededPiece>> pieces = LineCut(circles, placedToAcross, atAcross, equationAcross).Pieces(placed, isOnce);
            if (pieces)
                for (SeededPiece &piece : *pieces) {
                    piece.start = piece.start == SeededPiece::none ? piece.start : sourceOf[piece.start];
                    piece.end = piece.end == SeededPiece::none ? piece.end : sourceOf[piece.end];
                    for (gp_Pnt2d &p : piece.uv)
                        p = gp_Pnt2d(p.Y(), p.X());
                    for (std::vector<gp_Pnt2d> &spanned : piece.spans)
                        for (gp_Pnt2d &p : spanned)
                            p = gp_Pnt2d(p.Y(), p.X());
                }
            return {pieces, unplacedAt};
        }
        if (IsRuled()) {
            const auto along = [&](double u) {
                const gp_XYZ p = Local(u, 0.0);
                return cut.Along(p, Local(u, 1.0) - p);
            };
            const auto equation = [&](double u, double v) { return cut.Value(Local(u, v)); };
            // the discriminant along u: of degree 2 on a plane; trigonometric of degree 2 on a cylinder (the ruling's point
            // of degree 1, its direction fixed), 4 on a cone (both of degree 1)
            const Across across{kind == GeomAbs_Plane ? (size_t)2 : kind == GeomAbs_Cylinder ? (size_t)8 : (size_t)16, kind != GeomAbs_Plane};
            const QuadraticLines lines(along, across, u0, span, isPeriodic, 4 * nu);
            return {LineCut(lines, placedTo, at, equation).Pieces(seeds, isInside), unplacedAt};
        }
        // a ruled face against a torus: a quartic along each ruling, over the face's v and a line's width beyond
        if (torus && (kind == GeomAbs_Plane || kind == GeomAbs_Cylinder || kind == GeomAbs_Cone)) {
            const Lines l = LinesOf();
            const auto value = [&](double u, double v) { return LineValue(l, u, v); };
            const auto rounding = [&](double u, double v) { return LineRounding(l, u, v); };
            const auto toV = [](double t) { return t; };
            const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n, false,
                                        folds);
            return {LineCut(lines, placedTo, at, value).Pieces(seeds, isInside), unplacedAt};
        }
        // a sphere against a sphere or a torus: along each meridian, t = tan(v / 2), the other's equation times (1 + t^2)^2
        // (a quadric) or ^4 (a torus) is a polynomial of degree 4 or 8 in t; the window the face's v as t, within the poles
        if (kind == GeomAbs_Sphere) {
            const Lines l = LinesOf();
            const auto value = [&](double u, double t) { return LineValue(l, u, t); };
            const auto rounding = [&](double u, double t) { return LineRounding(l, u, t); };
            const auto toV = [&](double t) { return LineV(l, t); };
            const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n, isTurned,
                                        folds);
            const auto equation = [&](double u, double v) {
                const gp_XYZ x = Local(u, v);
                return torus ? TorusEquation(x) : cut.Value(x);
            };
            return {LineCut(lines, placedTo, at, equation).Pieces(seeds, isInside), unplacedAt};
        }
        // a torus against a torus (or one of their mirror planes): along each tube circle, v = c + 4 atan(t) about the middle c
        // of the face's v, the other's equation times (1 + t^2)^8 is a polynomial of degree 16 in t (a quarter angle: a whole turn within |t| < 1); the
        // window the face's v and a line's width beyond. Round the tube the window holds the stretch by the seam twice: each
        // seed also a turn on where that lies in it, a piece taken in the turn from v0 its middle lies in
        if (kind == GeomAbs_Torus) {
            const double c = 0.5 * (v0 + v1), margin = (v1 - v0) / (double)nv, turn = 2.0 * std::numbers::pi;
            const bool isRound = v1 - v0 >= turn - 1e-9;
            const Lines l = LinesOf();
            const auto toV = [&](double t) { return LineV(l, t); };
            const auto value = [&](double u, double t) { return LineValue(l, u, t); };
            const auto rounding = [&](double u, double t) { return LineRounding(l, u, t); };
            const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n, false,
                                        folds);
            std::vector<gp_Pnt2d> placed;
            std::vector<size_t> sourceOf;
            for (size_t k = 0; k < seeds.size(); ++k) {
                const double v = Nearest(seeds[k].Y(), c, turn);
                for (const double shift : {0.0, -turn, turn})
                    if (shift == 0.0 || (isRound && v + shift >= v0 - margin && v + shift <= v1 + margin)) {
                        placed.emplace_back(seeds[k].X(), v + shift);
                        sourceOf.push_back(k);
                    }
            }
            const auto isOnce = [&](const std::vector<gp_Pnt2d> &probes) {
                return (!isRound || (probes[1].Y() >= v0 && probes[1].Y() < v0 + turn)) && IsOnBothFaces(probes);
            };
            const auto equation = [&](double u, double v) {
                const gp_XYZ x = Local(u, v);
                return torus ? TorusEquation(x) : cut.Value(x);
            };
            std::optional<std::vector<SeededPiece>> pieces = LineCut(lines, placedTo, at, equation).Pieces(placed, isOnce);
            if (pieces)
                for (SeededPiece &piece : *pieces) {
                    piece.start = piece.start == SeededPiece::none ? piece.start : sourceOf[piece.start];
                    piece.end = piece.end == SeededPiece::none ? piece.end : sourceOf[piece.end];
                }
            return {pieces, unplacedAt};
        }
        return {};
    }

    // the torus's equation about its centre, (|q|^2 + R^2 - r^2)^2 - 4 R^2 (|q|^2 - (q.a)^2), at x about the flat face's
    // location
    double FlattenedCut::TorusEquation(const gp_XYZ &x) const {
        const gp_XYZ q = x - toTorus;
        const double R = torus->MajorRadius(), r = torus->MinorRadius(), qq = q.SquareModulus(), h = q.Dot(torus->Axis().Direction().XYZ());
        const double s = qq + R * R - r * r;
        return s * s - 4.0 * R * R * (qq - h * h);
    }

    gp_XYZ FlattenedCut::TorusGradient(const gp_XYZ &x) const {
        const gp_XYZ q = x - toTorus, a = torus->Axis().Direction().XYZ();
        const double R = torus->MajorRadius(), r = torus->MinorRadius(), s = q.SquareModulus() + R * R - r * r;
        return q * (4.0 * s) - (q - a * q.Dot(a)) * (8.0 * R * R);
    }

    // the other quadric's equation's rounding at x: its terms' sizes (a difference keeps the larger of the two)
    double FlattenedCut::QuadricRounding(const gp_XYZ &x) const {
        const double r = (x - cut.c).Modulus();
        return 8.0 * std::numeric_limits<double>::epsilon() * (cut.qSize * r * r + 2.0 * cut.bSize * r + cut.kSize);
    }

    // its rounding: of its largest term, and of x's own coordinates through its slope
    double FlattenedCut::TorusRounding(const gp_XYZ &x) const {
        const gp_XYZ q = x - toTorus;
        const double R = torus->MajorRadius(), r = torus->MinorRadius(), big = q.SquareModulus() + R * R + r * r;
        return 16.0 * std::numeric_limits<double>::epsilon() * (big * big + (x.Modulus() + toTorus.Modulus()) * TorusGradient(x).Modulus());
    }

    std::vector<std::vector<gp_Pnt2d>> FlattenedCut::Touches() const {
        std::vector<std::vector<gp_Pnt2d>> out;
        if (IsRuled()) {
            std::vector<gp_Pnt2d> touches;
            RuledTraced(touches);
            for (const gp_Pnt2d &p : touches)
                out.push_back({p});
            return out;
        }
        for (std::vector<gp_Pnt2d> &c : Traced())
            if (IsTouch(c))
                out.push_back(std::move(c));
        return out;
    }

    // the corrector: between two points one more on the cut, bisected across their chord at its middle. An interpolation
    // through points twice as dense lies about 16 times closer to both surfaces. Where the cut is not placed to OCC's
    // precision there the chord's own middle, as the tracer draws it (`Straighten`): put back onto the cut, the points
    // between would scatter about the straight ones
    std::vector<gp_Pnt2d> FlattenedCut::Refined(const std::vector<gp_Pnt2d> &curve) const {
        std::vector<gp_Pnt2d> out{curve.front()};
        for (size_t k = 0; k + 1 < curve.size(); ++k) {
            const gp_XY a = curve[k].XY(), chord = curve[k + 1].XY() - a;
            const gp_XY lo = a + chord * 0.5 + gp_XY(chord.Y(), -chord.X()) * 0.5, across(-chord.Y(), chord.X());
            const auto f = [&](double t) {
                const gp_XY p = lo + across * t;
                return DistanceToOther(p.X(), p.Y());
            };
            if (chord.Modulus() > 0.0 && (f(0.0) >= 0.0) != (f(1.0) >= 0.0)) {
                const gp_Pnt2d onCut(lo + across * Bisected(f, 0.0, 1.0));
                out.push_back(IsPlaced(onCut.X(), onCut.Y()) ? onCut : gp_Pnt2d(a + chord * 0.5));
            }
            out.push_back(curve[k + 1]);
        }
        return out;
    }

    // the cut's own point nearest x between two of its points: the stretch halved towards x, each middle put onto the cut,
    // down to a double's resolution of it. A traced curve's chords only sample it: which cut a point lies on is told by the
    // cut itself. The middle goes onto the cut's crossing of the chord's bisector nearest the chord, its bracket grown from
    // the middle (a ruling's chord is the cut; half its length across, in (u, v), reaches other cuts round the surface)
    gp_Pnt2d FlattenedCut::FootBetween(gp_Pnt2d from, gp_Pnt2d to, const gp_Pnt &x) const {
        for (int k = 0; k < halvings; ++k) {
            const gp_XY chord = to.XY() - from.XY(), at = (from.XY() + to.XY()) * 0.5, across(-chord.Y(), chord.X());
            const auto f = [&](double t) {
                const gp_XY p = at + across * t;
                return DistanceToOther(p.X(), p.Y());
            };
            double reach = std::ldexp(0.5, -halvings);
            while (reach < 0.5 && (f(-reach) >= 0.0) == (f(reach) >= 0.0))
                reach *= 2.0;
            const gp_Pnt2d middle(at + across * ((f(-reach) >= 0.0) == (f(reach) >= 0.0) ? 0.0 : Bisected(f, -reach, reach)));
            const gp_XYZ m = Point(middle.X(), middle.Y());
            (FromChord(x.XYZ(), Point(from.X(), from.Y()), m) <= FromChord(x.XYZ(), m, Point(to.X(), to.Y())) ? to : from) = middle;
        }
        return from;
    }

    // within the faces' tolerance of the other all over: the cut is no curve, the faces split where the other ends (planes
    // included, which IsSameSurface does not take)
    bool FlattenedCut::IsOnOneSurface(double tol) const {
        for (int i = 0; i <= 4; ++i)
            for (int j = 0; j <= 4; ++j)
                if (std::abs(DistanceToOther(u0 + (u1 - u0) * i / 4.0, v0 + (v1 - v0) * j / 4.0)) > tol)
                    return false;
        return true;
    }

    // in the frame the points come from; round the surface the turn about the middle of the face's window: a point on the
    // edge of a quarter cylinder at u 0 came out a whole turn on, its seed outside the face (fuzz seeds 3000, 3060, 3100:
    // a fillet's cut lost, the cut open where it crosses the fillet's edge)
    gp_Pnt2d FlattenedCut::ParametersOf(const gp_Pnt &x) const {
        const gp_Pnt p(x.XYZ() - origin);
        double u = 0.0, v = 0.0;
        switch (kind) {
            case GeomAbs_Plane:
                ElSLib::PlaneParameters(frame, p, u, v);
                break;
            case GeomAbs_Cylinder:
                ElSLib::CylinderParameters(frame, r1, p, u, v);
                break;
            case GeomAbs_Cone:
                ElSLib::ConeParameters(frame, r1, r2, p, u, v);
                break;
            case GeomAbs_Sphere:
                ElSLib::SphereParameters(frame, r1, p, u, v);
                break;
            default:
                ElSLib::TorusParameters(frame, r1, r2, p, u, v);
        }
        const double turn = 2.0 * std::numbers::pi;
        return {Nearest(u, 0.5 * (u0 + u1), kind == GeomAbs_Plane ? 0.0 : turn), Nearest(v, 0.5 * (v0 + v1), kind == GeomAbs_Torus ? turn : 0.0)};
    }

    // off the flat surface or, from its nearest point there, off the other
    double FlattenedCut::Gap(const gp_Pnt &x) const {
        const gp_Pnt2d uv = ParametersOf(x);
        return std::max(x.XYZ().Subtracted(Point(uv.X(), uv.Y())).Modulus(), std::abs(DistanceToOther(uv.X(), uv.Y())));
    }

    // moved by whole periods next to near: on its side of a seam
    gp_Pnt2d FlattenedCut::ParametersNear(const gp_Pnt &x, const gp_Pnt2d &near) const {
        const double uPeriod = kind == GeomAbs_Plane ? 0.0 : 2.0 * std::numbers::pi, vPeriod = kind == GeomAbs_Torus ? 2.0 * std::numbers::pi : 0.0;
        const gp_Pnt2d uv = ParametersOf(x);
        return {Nearest(uv.X(), near.X(), uPeriod), Nearest(uv.Y(), near.Y(), vPeriod)};
    }

    // in the face's own range at its first point (FootOn), continuous across its seams from there: moved by whole periods.
    // At a pole or an apex any u is the point: there its neighbour's, the meridian the curve comes along (a cut ends there,
    // at a junction)
    std::vector<gp_Pnt2d> FlattenedCut::OnFace(const BRepAdaptor_Surface &s, const std::vector<gp_Pnt> &points) const {
        const double uPeriod = s.IsUPeriodic() ? s.UPeriod() : 0.0, vPeriod = s.IsVPeriodic() ? s.VPeriod() : 0.0;
        std::vector<gp_Pnt2d> out;
        for (const gp_Pnt &x : points)
            out.push_back(FootOn(s, x));
        for (size_t k = 0; out.size() > 1 && k < out.size(); ++k)
            if (IsWhereAnyU(s, points[k]))
                out[k].SetX(out[k == 0 ? 1 : k - 1].X());
        for (size_t k = 1; k < out.size(); ++k)
            out[k] = gp_Pnt2d(Nearest(out[k].X(), out[k - 1].X(), uPeriod), Nearest(out[k].Y(), out[k - 1].Y(), vPeriod));
        return out;
    }

    std::vector<gp_Pnt2d> FlattenedCut::OnOther(const std::vector<gp_Pnt> &points) const { return OnFace(*with, points); }

    // a turned face's own (u, v) of points on it: its frame turned to the other's axis is not the face's (a sphere in a
    // torus's hole: its two close circles had no curve on the sphere's face, its split dropped one, fuzz seed 4052)
    std::vector<gp_Pnt2d> FlattenedCut::OnFlat(const std::vector<gp_Pnt> &points) const { return OnFace(*flatOwn, points); }

    std::vector<gp_Pnt2d> FlattenedCut::OnOther(const std::vector<gp_Pnt2d> &curve) const {
        std::vector<gp_Pnt> points;
        for (const gp_Pnt2d &p : curve)
            points.emplace_back(Point(p.X(), p.Y()));
        return OnOther(points);
    }

    // its v within 1e-12 of a turn all along
    std::optional<gp_Circ> FlattenedCut::CircleOf(const std::vector<gp_Pnt2d> &curve) const {
        if (curve.size() < 2 || kind == GeomAbs_Plane)
            return std::nullopt;
        const double v = curve.front().Y();
        for (const gp_Pnt2d &p : curve)
            if (std::abs(p.Y() - v) > 1e-12 * 2.0 * std::numbers::pi)
                return std::nullopt;
        const gp_XYZ z = frame.Direction().XYZ(), p = Local(0.0, v);
        return gp_Circ(gp_Ax2(gp_Pnt(origin + z * p.Dot(z)), frame.Direction(), frame.XDirection()), (p - z * p.Dot(z)).Modulus());
    }

}
