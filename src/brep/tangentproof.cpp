// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/tangentproof.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <variant>

#include "planex/brep/bezier.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/core/timer.hpp"

namespace planex2d {

    namespace {

        template <class P>
        Bezier<P> Scaled(Bezier<P> b, double k) {
            for (P &q : b.poles)
                q = q * k;
            return b;
        }

        // the face's normal direction along a piece of the section as a polynomial n (over a power of the weight): the gradient
        // of the face's implicit equation, a polynomial in the point p = A / W, with v = p - o (o the frame's origin, a its
        // axis): plane the normal, cylinder v - (v a) a, sphere v, cone cos^2 v - (v a) a, torus (|v|^2 + R^2 - r^2) v -
        // 2 R^2 (v - (v a) a). magnitude: the size of the terms the rounding is measured by; turn: the angle the normal
        // turns over the face's tube (its stored tolerance) at the largest bend, infinity where the cone's axis distance
        // is not bounded away from 0
        struct NormalForm {
            Bezier<Vector3> n;
            double magnitude = 1.0;
            double turn = 0.0;
            Bezier<Vector3> v;
            Vector3 axis;
            Bezier<double> lead{{0.0}}, axial{{0.0}};
            double radial = 0.0, formMagnitude = 1.0, variation = 0.0;

            // the Hessian of the implicit equation (over the normal's scale) on the vector xp, as a polynomial: lead |xp|^2 +
            // axial (xp . axis)^2 + radial (v . xp)^2 (plane: 0, cylinder |xp|^2 - (xp . a)^2, sphere |xp|^2, cone cos^2 |xp|^2 -
            // (xp . a)^2, torus (|v|^2 - (R^2 + r^2) W^2) |xp|^2 + 2 R^2 W^2 (xp . a)^2 + 2 (v . xp)^2)
            Bezier<double> Hessian(const Bezier<Vector3> &xp) const {
                const auto dot = [](const Vector3 &p, const Vector3 &q) { return Dot(p, q); };
                const auto product = [](double p, double q) { return p * q; };
                const Bezier<double> along = xp.Times(Bezier<Vector3>{{axis}}, dot);
                Bezier<double> sum = lead.Times(xp.Times(xp, dot), product).Plus(axial.Times(along.Times(along, product), product));
                if (radial != 0.0) {
                    const Bezier<double> across = v.Times(xp, dot);
                    sum = sum.Plus(Scaled(across.Times(across, product), radial));
                }
                return sum;
            }

            // the largest the Hessian's operator norm gets in that scale: the poles' largest |lead| + |axial| + radial |v|^2
            double HessianNorm() const {
                const auto largest = [](const auto &poles, const auto &norm) {
                    double top = 0.0;
                    for (const auto &q : poles)
                        top = std::max(top, norm(q));
                    return top;
                };
                const double along = largest(lead.poles, [](double q) { return std::abs(q); }) + largest(axial.poles, [](double q) { return std::abs(q); });
                const double across = largest(v.poles, [](const Vector3 &q) { return Dot(q, q); });
                return along + radial * across;
            }
        };

        NormalForm NormalFormOf(const LoftEnd &end, const Bezier<Homogeneous> &a) {
            if (const PlaneMap *plane = std::get_if<PlaneMap>(&end.support))
                return {Bezier<Vector3>{{plane->frame.Normal()}}, 1.0, 0.0};
            const AxisSystem &frame = std::holds_alternative<CylinderMap>(end.support) ? std::get<CylinderMap>(end.support).frame
                                    : std::holds_alternative<SphereMap>(end.support)   ? std::get<SphereMap>(end.support).frame
                                    : std::holds_alternative<ConeMap>(end.support)     ? std::get<ConeMap>(end.support).frame
                                                                                         : std::get<TorusMap>(end.support).frame;
            const Vector3 axis = frame.Normal();
            Bezier<Vector3> v;
            Bezier<double> w, h;
            double largest = 0.0, largestW = 0.0;
            for (const Homogeneous &q : a.poles) {
                v.poles.push_back(q.p - frame.Origin() * q.w);
                w.poles.push_back(q.w);
                h.poles.push_back(Dot(v.poles.back(), axis));
                largest = std::max(largest, Norm(v.poles.back()));
                largestW = std::max(largestW, q.w);
            }
            const auto along = [&](const Vector3 &q) { return axis * Dot(q, axis); };
            const auto times = [](double s, const Vector3 &q) { return q * s; };
            const auto product = [](double s, double t) { return s * t; };
            NormalForm f;
            f.magnitude = 2.0 * largest;
            if (const TorusMap *torus = std::get_if<TorusMap>(&end.support)) {
                const double big = torus->majorRadius, small = torus->minorRadius;
                const Bezier<double> w2 = w.Times(w, product);
                const Bezier<double> s = v.Times(v, [](const Vector3 &p, const Vector3 &q) { return Dot(p, q); }).Plus(Scaled(w2, big * big - small * small));
                Bezier<Vector3> flat = v;
                for (Vector3 &q : flat.poles)
                    q = q - along(q);
                f.n = s.Times(v, times).Plus(Scaled(w2.Times(flat, times), -2.0 * big * big));
                f.magnitude = (largest * largest + std::abs(big * big - small * small) * largestW * largestW) * largest + 2.0 * big * big * largestW * largestW * largest;
                // a spindle's normal turns without bound about its points on the axis
                f.turn = end.tolerance == 0.0 ? 0.0 : end.tolerance * std::max(1.0 / small, torus->IsSpindle() ? std::numeric_limits<double>::infinity() : 1.0 / (big - small));
                f.v = v;
                f.axis = axis;
                f.lead = v.Times(v, [](const Vector3 &p, const Vector3 &q) { return Dot(p, q); }).Plus(Scaled(w2, -(big * big + small * small)));
                f.axial = Scaled(w2, 2.0 * big * big);
                f.radial = 2.0;
                f.formMagnitude = 3.0 * largest * largest + (3.0 * big * big + small * small) * largestW * largestW;
                f.variation = (6.0 * (big + small + end.tolerance) * end.tolerance + 3.0 * end.tolerance * end.tolerance);
                return f;
            }
            const ConeMap *cone = std::get_if<ConeMap>(&end.support);
            const double cosine = cone ? std::cos(cone->halfAngle) : 1.0;
            for (const Vector3 &q : v.poles) {
                if (cone)
                    f.n.poles.push_back(q * (cosine * cosine) - along(q));
                else
                    f.n.poles.push_back(std::holds_alternative<SphereMap>(end.support) ? q : q - along(q));
            }
            if (cone && end.tolerance > 0.0) {
                double lowest = std::numeric_limits<double>::infinity(), sign = h.poles[0] > 0.0 ? 1.0 : -1.0;
                for (const double q : h.poles)
                    lowest = std::min(lowest, sign * q);
                f.turn = lowest > 0.0 ? end.tolerance * largestW / (lowest * std::tan(cone->halfAngle)) : std::numeric_limits<double>::infinity();
            }
            f.axis = axis;
            f.lead = Bezier<double>{{cone ? cosine * cosine : 1.0}};
            f.axial = Bezier<double>{{std::holds_alternative<SphereMap>(end.support) ? 0.0 : -1.0}};
            if (const CylinderMap *cylinder = std::get_if<CylinderMap>(&end.support))
                f.turn = end.tolerance / cylinder->radius;
            if (const SphereMap *sphere = std::get_if<SphereMap>(&end.support))
                f.turn = end.tolerance / sphere->radius;
            return f;
        }

        // the smallest coefficient of the poles along the first one's direction, less the rounding (16 (degree + 2) eps
        // times the magnitude): a lower bound on the norm of the polynomial, exact for it
        double LowerNorm(const std::vector<Vector3> &poles, double magnitude) {
            const Vector3 direction = Normalized(poles[0]);
            double low = std::numeric_limits<double>::infinity();
            for (const Vector3 &q : poles)
                low = std::min(low, Dot(q, direction));
            return low - 16.0 * (double)(poles.size() + 1) * std::numeric_limits<double>::epsilon() * magnitude;
        }

        // sin of the largest angle between the cross vector X = xp / W and the face's tangent plane along one piece, proven
        // for a plane, cylinder, sphere, cone and torus: with n the normal's polynomial (`NormalForm`) and E = n . xp,
        // sin <= max |E| / (min |n| min |xp|) + the tube's turn (the powers of W cancel); max |E| the largest Bernstein
        // coefficient of E, the minima `LowerNorm`, the coefficients' rounding 16 (degree + 2) eps times the largest
        // products; infinity where n or xp does not stay on one side of its first direction
        double PieceMiss(const LoftEnd &end, const Bezier<Homogeneous> &a, const Bezier<Homogeneous> &x) {
            const NormalForm f = NormalFormOf(end, a);
            Bezier<Vector3> xp;
            double largestX = 0.0;
            for (const Homogeneous &q : x.poles) {
                xp.poles.push_back(q.p);
                largestX = std::max(largestX, Norm(q.p));
            }
            const Bezier<double> e = f.n.Times(xp, [](const Vector3 &p, const Vector3 &q) { return Dot(p, q); });
            const double rounding = 16.0 * (double)(e.Degree() + 2) * std::numeric_limits<double>::epsilon() * f.magnitude * largestX;
            double top = 0.0;
            for (const double q : e.poles)
                top = std::max(top, std::abs(q) + rounding);
            const double lowN = LowerNorm(f.n.poles, f.magnitude), lowX = LowerNorm(xp.poles, largestX);
            return lowN > 0.0 && lowX > 0.0 ? top / (lowN * lowX) + f.turn : std::numeric_limits<double>::infinity();
        }

        // a plane, cylinder, sphere, cone or torus: faces whose normal and curvature are polynomial in the point
        bool IsClosedForm(const SurfaceMap &support) {
            return std::holds_alternative<PlaneMap>(support) || std::holds_alternative<CylinderMap>(support) || std::holds_alternative<SphereMap>(support) ||
                   std::holds_alternative<ConeMap>(support) || std::holds_alternative<TorusMap>(support);
        }

        // the distinct knot values of the section from its first to its last (the pieces' breaks)
        std::vector<double> SpanBreaks(const Curve<double, Vector3> &c) {
            std::vector<double> breaks;
            for (size_t i = c.degree; i + c.degree < c.knots.size(); ++i)
                if (breaks.empty() || c.knots[i] > breaks.back())
                    breaks.push_back(c.knots[i]);
            return breaks;
        }

        // the normal curvature's miss along one piece of the section a for a plane, cylinder, sphere, cone and torus: the blend's
        // cross curve has the velocity X1 = x1 / W and the acceleration X2 = x2 / W (the poles' weights are the section's); the
        // face's normal section along X1 has n . X2 = -X1^T Hn X1 (Hn the Hessian of the implicit equation over the normal's
        // scale, `NormalForm::Hessian`), so E = n . x2 + Hn(x1) is a polynomial and the miss in 1/length is
        // |E| W / (|n| |x1|^2) at each point: at most max |E| (the largest Bernstein coefficient, its rounding 16 (degree + 2) eps
        // times the largest products) times the largest weight over the lowest |n| and |x1| squared (`LowerNorm`), plus the
        // tube's turn times |X2| / |X1|^2 and, for the torus, the Hessian's change over the tube, and the blend's own tilt (the
        // piece's proven sine, `PieceMiss`) times |X2| / |X1|^2 (its normal's turn) and (2 sine + sine^2) times the Hessian's
        // norm over |n| (X1's part off the tangent plane); infinity where n or x1 does not stay on one side of its first direction
        double PieceCurvature(const LoftEnd &end, const Bezier<Homogeneous> &a, const Bezier<Homogeneous> &x1, const Bezier<Homogeneous> &x2) {
            const NormalForm f = NormalFormOf(end, a);
            const auto dot = [](const Vector3 &p, const Vector3 &q) { return Dot(p, q); };
            Bezier<Vector3> xp, x2p;
            double largest1 = 0.0, largest2 = 0.0, largestW = 0.0;
            for (const Homogeneous &q : x1.poles) {
                xp.poles.push_back(q.p);
                largest1 = std::max(largest1, Norm(q.p));
            }
            for (const Homogeneous &q : x2.poles) {
                x2p.poles.push_back(q.p);
                largest2 = std::max(largest2, Norm(q.p));
            }
            for (const Homogeneous &q : a.poles)
                largestW = std::max(largestW, q.w);
            const Bezier<double> e = f.n.Times(x2p, dot).Plus(f.Hessian(xp));
            const double rounding = 16.0 * (double)(e.Degree() + 2) * std::numeric_limits<double>::epsilon() * (f.magnitude * largest2 + f.formMagnitude * largest1 * largest1);
            double top = 0.0;
            for (const double q : e.poles)
                top = std::max(top, std::abs(q) + rounding);
            const double lowN = LowerNorm(f.n.poles, f.magnitude), lowX = LowerNorm(xp.poles, largest1);
            if (!(lowN > 0.0 && lowX > 0.0))
                return std::numeric_limits<double>::infinity();
            const double tilt = PieceMiss(end, a, x1);
            return top * largestW / (lowN * lowX * lowX) + (f.turn + tilt) * largest2 * largestW / (lowX * lowX) + f.variation * largestW * largestW * largestW / lowN +
                   (2.0 * tilt + tilt * tilt) * f.HessianNorm() * largestW / lowN;
        }

        // a value with a bound on its error, carried through sums and products (each operation's own rounding within eps |result|)
        struct Tracked {
            double v = 0.0, e = 0.0;

            Tracked operator+(const Tracked &o) const {
                const double sum = v + o.v;
                return {sum, e + o.e + std::numeric_limits<double>::epsilon() * std::abs(sum)};
            }
            Tracked operator-(const Tracked &o) const { return *this + Tracked{-o.v, o.e}; }
            Tracked operator*(const Tracked &o) const {
                const double product = v * o.v;
                return {product, std::abs(v) * o.e + std::abs(o.v) * e + e * o.e + std::numeric_limits<double>::epsilon() * std::abs(product)};
            }
        };

        struct TrackedVector {
            Tracked x, y, z;

            static TrackedVector Of(const Vector3 &p, double error) { return {{p.x, error}, {p.y, error}, {p.z, error}}; }
            TrackedVector Times(const Tracked &s) const { return {x * s, y * s, z * s}; }
            TrackedVector Plus(const TrackedVector &o) const { return {x + o.x, y + o.y, z + o.z}; }
            Tracked Dot(const TrackedVector &o) const { return x * o.x + y * o.y + z * o.z; }
            TrackedVector Cross(const TrackedVector &o) const { return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x}; }
        };

        // one Bezier piece a of a section (its numerator and weight) with its cross vector's numerator x, on a B-spline face: the
        // pre-image (U(t), V(t)) in the face's own (U, V), the polynomial of `degree` through the feet of the section's points at
        // the Chebyshev nodes, is the face's point S(U(t), V(t)); the angle is proven against the face's normal there. The normal turns by at most 5e-8 times the face's
        // curvature between that point and the section's own
        struct PreImage {
            static constexpr size_t degree = 5;
            struct Bound {
                double distance = 0.0, sine = 0.0, rounding = 0.0;
            };
            const BSplineMap &map;
            const std::vector<BSplineMap::Patch> &patches;
            const OffsetMap *offset;
            Bezier<Homogeneous> a, x;
            std::array<std::vector<double>, 2> fit;
            Bezier<Homogeneous> y;

            // the own parameter range of direction k (0 U, 1 V), and whether it is closed
            std::array<double, 2> Range(size_t k) const {
                const std::vector<double> &knots = k == 0 ? map.uKnots : map.vKnots;
                const size_t d = k == 0 ? map.uDegree : map.vDegree;
                return {knots[d], knots[knots.size() - d - 1]};
            }

            bool IsClosed(size_t k) const { return k == 0 ? map.isUClosed : map.isVClosed; }

            // the feet follow the section across a closed direction's seam: each taken as the representative nearest the last.
            // on a B-spline face each foot by Newton from the last one (the previous piece's too) where it settles within the
            // tolerance (the section runs on the face), else by ToUV's search of the whole face
            bool Fitted(double tolerance, std::optional<Vertex> &last) {
                std::array<std::vector<double>, 2> values;
                for (size_t j = 0; j <= degree; ++j) {
                    const Homogeneous q = a.At(ssi::Node(0.0, 1.0, j, degree));
                    const Vector3 p = q.p * (1.0 / q.w);
                    const std::optional<Vertex> near = !offset && last ? map.FootNear(p, *last, std::max(tolerance, ssi::PointRounding(Norm(p)))) : std::nullopt;
                    const Vertex foot = near ? *near : offset ? offset->ToUV(p) : map.ToUV(p);
                    last = foot;
                    if (!(Norm((offset ? offset->ToXYZ(foot) : map.ToXYZ(foot)) - p) <= std::max(tolerance, ssi::PointRounding(Norm(p)))))
                        return false;
                    const std::array<double, 2> own{foot.x / (offset ? offset->uScale : map.uScale), foot.y / (offset ? offset->vScale : map.vScale)};
                    for (size_t k = 0; k < 2; ++k) {
                        double value = own[k];
                        if (j > 0 && IsClosed(k)) {
                            const double period = Range(k)[1] - Range(k)[0];
                            value -= period * std::round((value - values[k].back()) / period);
                        }
                        values[k].push_back(value);
                    }
                }
                fit = {ssi::ChebyshevOf(values[0]), ssi::ChebyshevOf(values[1])};
                return true;
            }

            Vertex At(double t) const { return {ssi::ChebyshevAt(fit[0], 2.0 * t - 1.0), ssi::ChebyshevAt(fit[1], 2.0 * t - 1.0)}; }

            std::vector<double> Breaks() const {
                std::vector<double> t{0.0, 1.0};
                for (size_t k = 0; k < 2; ++k) {
                    const std::vector<double> &knots = k == 0 ? map.uKnots : map.vKnots;
                    const size_t d = k == 0 ? map.uDegree : map.vDegree;
                    const double period = Range(k)[1] - Range(k)[0];
                    const size_t first = IsClosed(k) ? d : d + 1, end = IsClosed(k) ? knots.size() - d : knots.size() - d - 1;
                    for (size_t i = first; i < end; ++i)
                        for (int m = IsClosed(k) ? -1 : 0; m <= (IsClosed(k) ? 1 : 0); ++m) {
                            std::vector<double> c = fit[k];
                            c[0] -= knots[i] + (double)m * period;
                            double spread = 0.0;
                            for (const double q : c)
                                spread += std::abs(q);
                            if (spread <= 64.0 * std::numeric_limits<double>::epsilon() * (1.0 + std::abs(knots[i])))
                                continue;
                            for (const double r : ssi::ChebyshevRoots(c))
                                if (r > -1.0 && r < 1.0)
                                    t.push_back(0.5 * (r + 1.0));
                        }
                }
                std::ranges::sort(t);
                t.erase(std::unique(t.begin(), t.end()), t.end());
                return t;
            }

            // the pre-image's evaluation: the Clenshaw sum within (2 degree + 8) eps of the coefficients' sizes, the node's
            // own rounding through the slope (Markov: k^2 |c_k|)
            double ArgumentRounding() const {
                double sum = 0.0;
                for (const std::vector<double> &c : fit)
                    for (size_t k = 0; k < c.size(); ++k)
                        sum += (1.0 + (double)(k * k)) * std::abs(c[k]);
                return (double)(2 * degree + 8) * std::numeric_limits<double>::epsilon() * sum;
            }

            // the offset face's point S + d n against the section's C, from rho = S - C = e / q (q the weights' product, at
            // least q0) and the normal's numerator N (at least n0 long): the part of rho across n at most |e x N| / (q0 n0), the part
            // along n within |rho . n| - |d| at most (|e|^2 - d^2 q^2 over q0^2 and the across part's square) / |d| once e . N
            // is proven of the sign of -d; infinity where it is not
            static double OffsetDistance(const std::array<ssi::Chebyshev2, 3> &cross, const ssi::Chebyshev2 &roundCross, const ssi::Chebyshev2 &along, const ssi::Chebyshev2 &roundAlong,
                                         const ssi::Chebyshev2 &square, const ssi::Chebyshev2 &roundSquare, const ssi::Chebyshev2 &ws, double q0, double n0, double move) {
                const ssi::Chebyshev2 one(1, 1, 1.0);
                double across = 0.0;
                for (const ssi::Chebyshev2 &c : cross) {
                    const ssi::Bounded f = ssi::Bounded::FromValues(c, roundCross, ws, one);
                    const double m = f.f.Mass() + f.r.Mass();
                    across += m * m;
                }
                across = std::sqrt(across) / (q0 * n0);
                const ssi::Bounded sq = ssi::Bounded::FromValues(square, roundSquare, ws, one);
                if (!(ssi::Bounded::FromValues(along, roundAlong, ws, one).Values().lo > 0.0))
                    return std::numeric_limits<double>::infinity();
                return across + ((sq.f.Mass() + sq.r.Mass()) / (q0 * q0) + across * across) / std::abs(move);
            }

            // the feet's own rounding (`ToUV` to the parameters' rounding over the face's ranges): a section along the face's
            // border has its pre-image there only to it, between the nodes too (the door top's border, the car's side glass)
            double FootRounding() const { return ssi::PointRounding(std::max(Range(0)[1] - Range(0)[0], Range(1)[1] - Range(1)[0])); }

            // the shift into the own range of the cell's midpoint pre-image (a closed direction's period) and the index of the patch
            // holding it, within the evaluation's and the feet's rounding; none where no patch does
            std::optional<std::pair<Vertex, size_t>> Locate(double t0, double t1) const {
                const double delta = ArgumentRounding() + FootRounding();
                const Vertex raw = At(0.5 * (t0 + t1));
                const Vertex shift{IsClosed(0) ? -(Range(0)[1] - Range(0)[0]) * std::floor((raw.x - Range(0)[0]) / (Range(0)[1] - Range(0)[0])) : 0.0,
                                   IsClosed(1) ? -(Range(1)[1] - Range(1)[0]) * std::floor((raw.y - Range(1)[0]) / (Range(1)[1] - Range(1)[0])) : 0.0};
                const Vertex mid = raw + shift;
                const auto patch = std::ranges::find_if(patches, [&](const BSplineMap::Patch &b) { return b.U0 - delta <= mid.x && mid.x <= b.U1 + delta && b.V0 - delta <= mid.y && mid.y <= b.V1 + delta; });
                if (patch == patches.end())
                    return std::nullopt;
                return std::pair<Vertex, size_t>{shift, (size_t)(patch - patches.begin())};
            }

            // on t0 to t1 inside one patch of the face (the one holding its midpoint's pre-image): per node of the degree of the
            // forms the values e = W_C N_S - W_S N_C (the miss's numerator, vector), E = n . x with n = W^4 S_U x S_V (the
            // normal's numerator) and the weight W(U, V), in Chebyshev form from the values (`Bounded::FromValues`), each value
            // within its factors' roundings (`RoundingOn`) and, to first order, the pre-image's own rounding carried through the
            // face's slopes; distance: |S - C| <= |e| / (W W_C), sine: |E| / (min n . n_0 min |x|) (n_0 the first node's
            // direction), each infinity where its minimum is not above 0
            Bound Piece(double t0, double t1) const {
                const double eps = std::numeric_limits<double>::epsilon(), infinity = std::numeric_limits<double>::infinity(), delta = ArgumentRounding();
                const std::optional<std::pair<Vertex, size_t>> placed = Locate(t0, t1);
                if (!placed)
                    return {infinity, infinity};
                const Vertex shift = placed->first;
                const BSplineMap::Patch *const patch = &patches[placed->second];
                const size_t p = map.uDegree, q = map.vDegree, dc = a.Degree(), dx = x.Degree();
                // n = W^4 S_U x S_V: of degree 4p + 4q - 2 in (U, V) on a rational face, S_U x S_V's 2p + 2q - 2 where W is 1
                const size_t normalDegree = map.weights.empty() ? 2 * p + 2 * q - 2 : 4 * p + 4 * q - 2;
                const size_t d = std::max({degree * (p + q) + dc, degree * normalDegree + dx, offset ? degree * (5 * p + 5 * q - 2) + dc : 0});
                double sizeN = 0.0, sizeW = 0.0, sizeX = 0.0, wClow = infinity, slopes = 0.0;
                for (const Homogeneous &h : a.poles) {
                    sizeN = std::max(sizeN, Norm(h.p));
                    sizeW = std::max(sizeW, h.w);
                    wClow = std::min(wClow, h.w);
                }
                for (const Homogeneous &h : x.poles)
                    sizeX = std::max(sizeX, Norm(h.p));
                const double dNC = 8.0 * (double)(dc + 1) * eps * sizeN, dWC = 8.0 * (double)(dc + 1) * eps * sizeW, dXC = 8.0 * (double)(dx + 1) * eps * sizeX;
                std::array<ssi::Chebyshev2, 3> e{ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1)};
                ssi::Chebyshev2 sine(d + 1, 1), lowN(d + 1, 1), weight(d + 1, 1), roundE(d + 1, 1), roundSine(d + 1, 1), roundN(d + 1, 1), roundW(d + 1, 1);
                std::array<ssi::Chebyshev2, 3> cross{ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1)};
                ssi::Chebyshev2 along(d + 1, 1), square(d + 1, 1), roundCross(d + 1, 1), roundAlong(d + 1, 1), roundSquare(d + 1, 1);
                const double move = offset ? offset->distance : 0.0;
                Vector3 direction{};
                static const Timer sampling("planex brep tangent proof piece nodes"), forming("planex brep tangent proof piece forms");
                std::optional<Region> timed(std::in_place, sampling);
                std::vector<Vertex> uvs;
                for (size_t j = 0; j <= d; ++j)
                    uvs.push_back(At(ssi::Node(t0, t1, j, d)) + shift);
                const std::vector<std::pair<BSplineMap::Derivatives, double>> derivatives = map.DerivativesOn(*patch, uvs, 1);
                for (size_t j = 0; j <= d; ++j) {
                    const double t = ssi::Node(t0, t1, j, d);
                    const Vertex &uv = uvs[j];
                    const auto &[s, w] = derivatives[j];
                    const BSplineMap::Rounding rs = map.RoundingOn(*patch, uv.x, uv.y, 2);
                    double slopeW = 0.0;
                    if (!map.weights.empty()) {
                        const BSplineMap::Lifted lifted = map.LiftedAt(*patch, uv.x, uv.y, 1);
                        slopeW = std::abs(lifted.w[1]) + std::abs(lifted.w[2]);
                    }
                    const double a1 = rs.size[1][0], b1 = rs.size[0][1], rel = rs.relative;
                    slopes = std::max(slopes, a1 + b1);
                    const Homogeneous c = a.At(t);
                    const Vector3 nS = s[0][0] * w, xp = x.At(t).p;
                    const Vector3 diff = nS * c.w - c.p * w;
                    e[0].At(j, 0) = diff.x;
                    e[1].At(j, 0) = diff.y;
                    e[2].At(j, 0) = diff.z;
                    const double dNS = w * rs.size[0][0] * (2.0 * rel + eps), dWS = map.weights.empty() ? 0.0 : rel * w;
                    roundE.At(j, 0) = std::abs(c.w) * dNS + Norm(nS) * dWC + std::abs(w) * dNC + Norm(c.p) * dWS + 4.0 * eps * (std::abs(c.w) * Norm(nS) + std::abs(w) * Norm(c.p)) +
                                      c.w * w * (a1 + b1) * delta + (c.w * Norm(nS) + Norm(c.p)) * slopeW * delta;
                    const double w4 = w * w * w * w;
                    const Vector3 n = Cross(s[1][0], s[0][1]) * w4;
                    if (j == 0)
                        direction = Normalized(n);
                    const double dn = w4 * a1 * b1 * 16.0 * (rel + eps) + w4 * ((rs.size[2][0] + rs.size[1][1]) * b1 + a1 * (rs.size[1][1] + rs.size[0][2])) * delta +
                                      4.0 * w * w * w * a1 * b1 * slopeW * delta;
                    sine.At(j, 0) = Dot(n, xp);
                    roundSine.At(j, 0) = Norm(xp) * dn + Norm(n) * dXC + 4.0 * eps * Norm(n) * Norm(xp);
                    lowN.At(j, 0) = Dot(n, direction);
                    roundN.At(j, 0) = dn + 4.0 * eps * Norm(n);
                    weight.At(j, 0) = w;
                    roundW.At(j, 0) = dWS + slopeW * delta;
                    if (offset) {
                        const Vector3 product = Cross(diff, n);
                        cross[0].At(j, 0) = product.x;
                        cross[1].At(j, 0) = product.y;
                        cross[2].At(j, 0) = product.z;
                        roundCross.At(j, 0) = Norm(diff) * dn + Norm(n) * roundE.At(j, 0) + 4.0 * eps * Norm(diff) * Norm(n);
                        along.At(j, 0) = move > 0.0 ? -Dot(diff, n) : Dot(diff, n);
                        roundAlong.At(j, 0) = roundCross.At(j, 0);
                        const double q2 = c.w * w, dq = std::abs(c.w) * roundW.At(j, 0) + w * dWC;
                        square.At(j, 0) = Dot(diff, diff) - move * move * q2 * q2;
                        roundSquare.At(j, 0) = 2.0 * Norm(diff) * roundE.At(j, 0) + 2.0 * move * move * q2 * dq + 4.0 * eps * (Dot(diff, diff) + move * move * q2 * q2);
                    }
                }
                timed.emplace(forming);
                const ssi::Chebyshev2 &ws = ssi::ChebyshevWeights(d), one(1, 1, 1.0);
                double bound = 0.0, roundingBound = 0.0;
                for (const ssi::Chebyshev2 &c : e) {
                    const ssi::Bounded f = ssi::Bounded::FromValues(c, roundE, ws, one);
                    const double m = f.f.Mass() + f.r.Mass();
                    bound += m * m;
                    roundingBound += f.r.Mass() * f.r.Mass();
                }
                const ssi::Range wRange = ssi::Bounded::FromValues(weight, roundW, ws, one).Values();
                const ssi::Range eRange = ssi::Bounded::FromValues(sine, roundSine, ws, one).Values();
                const ssi::Range nRange = ssi::Bounded::FromValues(lowN, roundN, ws, one).Values();
                const Bezier<Homogeneous> part = x.Part(t0, t1);
                std::vector<Vector3> xs;
                for (const Homogeneous &h : part.poles)
                    xs.push_back(h.p);
                const double lowX = LowerNorm(xs, sizeX);
                Bound out{infinity, infinity};
                // a pre-image up to the feet's rounding past the face's border: its point that much times the slopes from the face's
                if (wRange.lo > 0.0 && wClow > 0.0 && !offset) {
                    out.rounding = std::sqrt(roundingBound) / (wRange.lo * wClow) + FootRounding() * slopes;
                    out.distance = std::sqrt(bound) / (wRange.lo * wClow) + FootRounding() * slopes;
                }
                if (wRange.lo > 0.0 && wClow > 0.0 && nRange.lo > 0.0 && offset)
                    out.distance = OffsetDistance(cross, roundCross, along, roundAlong, square, roundSquare, ws, wRange.lo * wClow, nRange.lo, move);
                if (nRange.lo > 0.0 && lowX > 0.0)
                    out.sine = std::max(std::abs(eRange.lo), std::abs(eRange.hi)) / (nRange.lo * lowX);
                return out;
            }

            // one node of the curvature forms: the face's derivatives at the pre-image's point scaled to polynomials (Zu = W^2 S_u,
            // Zv, Zuu = W^3 S_uu, Zuv, Zvv; W the face's weight) with their roundings (the values' relative one and the pre-image's
            // own through the next derivatives), M = Zu x Zv, and the section's vectors x1, x2 and weight Wc there
            struct Sample {
                TrackedVector m;
                std::array<Tracked, 7> q;
            };

            // q: [0] H, [1] W, [2] |Zuu|^2, [3] |Zuv|^2, [4] |Zvv|^2, [5] |Zu|^2, [6] |Zv|^2, where, with X1 = x1 / Wc, X2 = x2 / Wc, m = S_u x S_v,
            // a = (X1 x S_v) . m / |m|^2 and b = (S_u x X1) . m / |m|^2 (X1's tangent part in S_u, S_v), G = |m|^4 m . X2 - m . (S_uu a^2 +
            // 2 S_uv a b + S_vv b^2) = |m|^5 (n . X2 - II(X1, X1)) and H = Wc^2 W^20 G, a polynomial in t: Wc |M|^4 (M . x2) - W M . (Zuu a'^2 + 2 Zuv
            // a' b' + Zvv b'^2) with a' = (x1 x Zv) . M, b' = (Zu x x1) . M
            Sample Sampled(double t, const BSplineMap::Patch &patch, const Vertex &shift, double delta, double dx1, double dx2, double dWC) const {
                const Vertex uv = At(t) + shift;
                const auto [s, w] = map.DerivativesOn(patch, uv.x, uv.y, 2);
                const BSplineMap::Rounding rs = map.RoundingOn(patch, uv.x, uv.y, 3);
                const BSplineMap::Lifted lifted = map.LiftedAt(patch, uv.x, uv.y, 1);
                const Tracked weight{w, (map.weights.empty() ? 0.0 : rs.relative * w) + (std::abs(lifted.w[1]) + std::abs(lifted.w[2])) * delta};
                const auto derivative = [&](size_t k, size_t l, const Tracked &scale) {
                    return TrackedVector::Of(s[k][l], rs.relative * rs.size[k][l] + delta * (rs.size[k + 1][l] + rs.size[k][l + 1])).Times(scale);
                };
                const Tracked w2 = weight * weight, w3 = w2 * weight;
                const TrackedVector zu = derivative(1, 0, w2), zv = derivative(0, 1, w2), zuu = derivative(2, 0, w3), zuv = derivative(1, 1, w3), zvv = derivative(0, 2, w3);
                const TrackedVector m = zu.Cross(zv);
                const TrackedVector x1 = TrackedVector::Of(x.At(t).p, dx1), x2 = TrackedVector::Of(y.At(t).p, dx2);
                const Tracked wc{a.At(t).w, dWC}, two{2.0, 0.0};
                const Tracked alpha = x1.Cross(zv).Dot(m), beta = zu.Cross(x1).Dot(m), mm = m.Dot(m);
                const TrackedVector inner = zuu.Times(alpha * alpha).Plus(zuv.Times(alpha * beta * two)).Plus(zvv.Times(beta * beta));
                return {m, {wc * mm * mm * m.Dot(x2) - weight * m.Dot(inner), weight, zuu.Dot(zuu), zuv.Dot(zuv), zvv.Dot(zvv), zu.Dot(zu), zv.Dot(zv)}};
            }

            // the degree in t of the polynomials of `Sampled`: the pre-image's degree times the face's, as the forms' products count
            size_t CurvatureDegree() const {
                const size_t total = map.uDegree + map.vDegree, dc = a.Degree(), dx = x.Degree(), dy = y.Degree();
                const bool isRational = !map.weights.empty();
                const size_t dW = isRational ? degree * total : 0, dZ1 = degree * (isRational ? 2 * total - 1 : total - 1), dZ2 = degree * (isRational ? 3 * total - 2 : total - 2);
                const size_t dM = 2 * dZ1, dAlpha = dx + dZ1 + dM;
                return std::max({dc + 5 * dM + dy, dW + dM + dZ2 + 2 * dAlpha, 2 * dZ2, dM, dW});
            }

            // the normal curvature's miss along one cell t0 to t1 (inside one patch) as `ProvenMiss`'s per-cell proof: |H| of `Sampled` at
            // the nodes of its degree (`Bounded::FromValues`, the values' rounding carried), over |M|^5 |x1|^2 (|M| from below along the first
            // node's direction, |x1| from below `LowerNorm`): H / (|M|^5 |x1|^2) = |n . X2 - II(X1, X1)| / |X1|^2, the miss in 1/length; plus the blend's
            // tilt (this cell's proven sine) times |X2| / |X1|^2 (its normal's turn) and (2 tilt + tilt^2) times the face's largest normal
            // curvature in any direction, from below by (|Zuu| |Zv|^2 + 2 |Zuv| |Zu| |Zv| + |Zvv| |Zu|^2) W / |M|^2 with the norms' maxima.
            // Infinity where |M| or |x1| is not proven off 0
            double Curvature(double t0, double t1, double tilt) const {
                const double infinity = std::numeric_limits<double>::infinity(), eps = std::numeric_limits<double>::epsilon();
                const std::optional<std::pair<Vertex, size_t>> placed = Locate(t0, t1);
                if (!placed)
                    return infinity;
                const size_t d = CurvatureDegree(), dc = a.Degree(), dx = x.Degree(), dy = y.Degree();
                double sizeX = 0.0, sizeY = 0.0, sizeW = 0.0, sizeN = 0.0;
                for (const Homogeneous &h : a.poles)
                    sizeW = std::max(sizeW, h.w);
                for (const Homogeneous &h : x.poles)
                    sizeX = std::max(sizeX, Norm(h.p));
                for (const Homogeneous &h : y.poles)
                    sizeY = std::max(sizeY, Norm(h.p));
                std::vector<Sample> samples;
                for (size_t j = 0; j <= d; ++j)
                    samples.push_back(Sampled(ssi::Node(t0, t1, j, d), patches[placed->second], placed->first, ArgumentRounding(), 8.0 * (double)(dx + 1) * eps * sizeX,
                                              8.0 * (double)(dy + 1) * eps * sizeY, 8.0 * (double)(dc + 1) * eps * sizeW));
                const Vector3 direction = Normalized(Vector3{samples[0].m.x.v, samples[0].m.y.v, samples[0].m.z.v});
                std::array<ssi::Chebyshev2, 8> values{ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1),
                                                      ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1)};
                std::array<ssi::Chebyshev2, 8> errors = values;
                for (size_t j = 0; j <= d; ++j) {
                    const Tracked along = samples[j].m.x * Tracked{direction.x, 0.0} + samples[j].m.y * Tracked{direction.y, 0.0} + samples[j].m.z * Tracked{direction.z, 0.0};
                    sizeN = std::max(sizeN, Norm(Vector3{samples[j].m.x.v, samples[j].m.y.v, samples[j].m.z.v}));
                    for (size_t k = 0; k < 8; ++k) {
                        const Tracked &q = k == 7 ? along : samples[j].q[k];
                        values[k].At(j, 0) = q.v;
                        errors[k].At(j, 0) = q.e;
                    }
                }
                const ssi::Chebyshev2 &ws = ssi::ChebyshevWeights(d), one(1, 1, 1.0);
                std::array<ssi::Range, 8> range;
                for (size_t k = 0; k < 8; ++k)
                    range[k] = ssi::Bounded::FromValues(values[k], errors[k], ws, one).Values();
                std::vector<Vector3> xs;
                for (const Homogeneous &h : x.Part(t0, t1).poles)
                    xs.push_back(h.p);
                const double lowX = LowerNorm(xs, sizeX), lowM = range[7].lo;
                if (!(lowM > 0.0 && lowX > 0.0))
                    return infinity;
                const auto top = [&](size_t k) { return std::max(std::abs(range[k].lo), std::abs(range[k].hi)); };
                const double kappa = (std::sqrt(top(2)) * top(6) + 2.0 * std::sqrt(top(3) * top(5) * top(6)) + std::sqrt(top(4)) * top(5)) * range[1].hi / (lowM * lowM);
                return top(0) / (std::pow(lowM, 5) * lowX * lowX) + tilt * sizeY * sizeW / (lowX * lowX) + (2.0 * tilt + tilt * tilt) * kappa;
            }
        };

        // sin of the largest angle between the cross vector and the tangent plane of a B-spline face along the section c (its
        // cross vector's poles d1), over every piece of the section cut at the pre-image's crossings of the face's knots
        // (`PreImage`); infinity where a piece has no pre-image within the 5e-8 plus the proof's own rounding or an interval is
        // not proven
        // atCrease: the first or last piece touches a crease of the supports, its miss in creaseMiss instead
        double BSplineMiss(const LoftEnd &end, const BSplineMap &map, const OffsetMap *offset, const Curve<double, Vector3> &c, const std::vector<Vector3> &d1,
                           const std::array<bool, 2> &atCrease = {}, double *creaseMiss = nullptr) {
            constexpr double fitted = 5e-8;
            static const Timer fitting("planex brep tangent proof pre-image fits"), bounding("planex brep tangent proof pieces");
            Curve<double, Vector3> x = c;
            x.poles = d1;
            const std::vector<double> breaks = SpanBreaks(c);
            const std::vector<BSplineMap::Patch> patches = map.Patches();
            const std::vector<Bezier<Homogeneous>> as = BezierPieces(c, breaks), xs = BezierPieces(x, breaks);
            double worst = 0.0;
            std::optional<Vertex> last;
            for (size_t m = 0; m < as.size(); ++m) {
                PreImage f{map, patches, offset, as[m], xs[m], {}};
                std::optional<Region> timed(std::in_place, fitting);
                if (!f.Fitted(end.tolerance, last))
                    return std::numeric_limits<double>::infinity();
                timed.emplace(bounding);
                const std::vector<double> t = f.Breaks();
                double &into = creaseMiss && ((m == 0 && atCrease[0]) || (m + 1 == as.size() && atCrease[1])) ? *creaseMiss : worst;
                for (size_t k = 0; k + 1 < t.size(); ++k) {
                    if (!(t[k + 1] > t[k]))
                        continue;
                    const PreImage::Bound bound = f.Piece(t[k], t[k + 1]);
                    if (!(bound.distance <= fitted + bound.rounding))
                        return std::numeric_limits<double>::infinity();
                    into = std::max(into, bound.sine);
                }
            }
            return worst;
        }

        // the normal curvature's miss (1/length, `PreImage::Curvature`) along the section c of a B-spline face (its cross vector's poles d1 and
        // acceleration's poles d2) over every piece cut at the pre-image's crossings of the face's knots; infinity where not proven. The
        // gap between the pre-image's point and the section's (5e-8) turns the normal by at most 5e-8 times the face's
        // curvature: as `BSplineMiss`, named in the docstring
        double BSplineCurvature(const LoftEnd &end, const BSplineMap &map, const Curve<double, Vector3> &c, const std::vector<Vector3> &d1, const std::vector<Vector3> &d2) {
            constexpr double fitted = 5e-8;
            Curve<double, Vector3> x = c, y = c;
            x.poles = d1;
            y.poles = d2;
            const std::vector<double> breaks = SpanBreaks(c);
            const std::vector<BSplineMap::Patch> patches = map.Patches();
            const std::vector<Bezier<Homogeneous>> as = BezierPieces(c, breaks), xs = BezierPieces(x, breaks), ys = BezierPieces(y, breaks);
            double worst = 0.0;
            std::optional<Vertex> last;
            for (size_t m = 0; m < as.size(); ++m) {
                PreImage f{map, patches, nullptr, as[m], xs[m], {}, ys[m]};
                if (!f.Fitted(end.tolerance, last))
                    return std::numeric_limits<double>::infinity();
                const std::vector<double> t = f.Breaks();
                for (size_t k = 0; k + 1 < t.size(); ++k) {
                    if (!(t[k + 1] > t[k]))
                        continue;
                    const PreImage::Bound bound = f.Piece(t[k], t[k + 1]);
                    if (!(bound.distance <= fitted))
                        return std::numeric_limits<double>::infinity();
                    worst = std::max(worst, f.Curvature(t[k], t[k + 1], bound.sine));
                }
            }
            return worst;
        }

    }

    // `PieceCurvature` over the pieces of the section c with its cross vector's poles d1 and acceleration's poles d2; none
    // where the face is not a plane, cylinder, sphere, cone or torus
    std::optional<double> ProvenCurvature(const LoftEnd &end, const Curve<double, Vector3> &c, const std::vector<Vector3> &d1, const std::vector<Vector3> &d2) {
        if (const BSplineMap *map = std::get_if<BSplineMap>(&end.support))
            return BSplineCurvature(end, *map, c, d1, d2);
        if (!IsClosedForm(end.support))
            return std::nullopt;
        Curve<double, Vector3> x1 = c, x2 = c;
        x1.poles = d1;
        x2.poles = d2;
        const std::vector<double> breaks = SpanBreaks(c);
        const std::vector<Bezier<Homogeneous>> a = BezierPieces(c, breaks), first = BezierPieces(x1, breaks), second = BezierPieces(x2, breaks);
        double worst = 0.0;
        for (size_t m = 0; m < a.size(); ++m)
            worst = std::max(worst, PieceCurvature(end, a[m], first[m], second[m]));
        return worst;
    }

    // `PieceMiss` over the pieces of the section c with its cross vector's poles d1, or `BSplineMiss` on a B-spline face; none
    // for a rolling-ball face
    // atCrease: the first or last piece touches a crease of the supports, its miss in creaseMiss instead
    std::optional<double> ProvenMiss(const LoftEnd &end, const Curve<double, Vector3> &c, const std::vector<Vector3> &d1, const std::array<bool, 2> &atCrease,
                                     double *creaseMiss) {
        if (const BSplineMap *map = std::get_if<BSplineMap>(&end.support))
            return BSplineMiss(end, *map, nullptr, c, d1, atCrease, creaseMiss);
        if (const OffsetMap *moved = std::get_if<OffsetMap>(&end.support))
            return BSplineMiss(end, moved->base, moved, c, d1, atCrease, creaseMiss);
        if (!IsClosedForm(end.support))
            return std::nullopt;
        Curve<double, Vector3> x = c;
        x.poles = d1;
        const std::vector<double> breaks = SpanBreaks(c);
        const std::vector<Bezier<Homogeneous>> a = BezierPieces(c, breaks), xs = BezierPieces(x, breaks);
        double worst = 0.0;
        for (size_t m = 0; m < a.size(); ++m) {
            double &into = creaseMiss && ((m == 0 && atCrease[0]) || (m + 1 == a.size() && atCrease[1])) ? *creaseMiss : worst;
            into = std::max(into, PieceMiss(end, a[m], xs[m]));
        }
        return worst;
    }

}
