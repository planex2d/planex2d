// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/measure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepGProp.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GProp_GProps.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Curve.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp.hxx>
#include <gp_Ax1.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Lin.hxx>
#include <gp_Mat.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <gp_XYZ.hxx>

#include "planex/core/config.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/integrations/netgenocc/shape3.hpp"

namespace planex2d {

    TopoDS_Shape OCCOf(const Planar &s, const AxisSystem &axes) {
        BRep_Builder builder;
        TopoDS_Compound all;
        builder.MakeCompound(all);
        Wire region = s.region, curves = s.curves;
        region.SetAxes(axes);
        curves.SetAxes(axes);
        if (!region.Empty())
            builder.Add(all, ToOCCFace(region));
        if (!curves.Empty()) {
            const Cleanup &c = config::state->cleanup;
            auto wires = ToOCCWires(curves, false, config::state->arc_fit, config::state->spline_fit,
                                    Cleanup{c.remove_edges_smaller, c.close_gaps_smaller, false, c.merge_collinear_closer});
            for (int i = 1; i <= wires->Length(); ++i)
                builder.Add(all, wires->Value(i));
        }
        return all;
    }

    namespace {

        // OCC's default Gauss rule is exact on a plane, cylinder, cone, sphere or torus bounded by lines, circles and
        // ellipses; on another surface, or one trimmed by another curve (a curve of intersection: a cylinder's wall around
        // a cross hole read 1.7e-5 off), its adaptive rule to this relative error
        constexpr double adaptiveError = 1e-10;

        // a degenerate edge (a cone's apex, a sphere's pole) has no curve to integrate along
        bool IsExactByDefault(const TopoDS_Shape &face) {
            if (BRepAdaptor_Surface(TopoDS::Face(face), false).GetType() > GeomAbs_Torus)
                return false;
            for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
                if (!BRep_Tool::Degenerated(TopoDS::Edge(e.Current())) && BRepAdaptor_Curve(TopoDS::Edge(e.Current())).GetType() > GeomAbs_Ellipse)
                    return false;
            return true;
        }

        bool AllExactByDefault(const std::vector<TopoDS_Shape> &faces) { return std::ranges::all_of(faces, IsExactByDefault); }

        // the area element, the area's first and second moments about c
        struct AreaMoments {
            using Sums = std::array<double, 10>;
            gp_XYZ c;

            Sums operator()(const gp_Pnt &p, const gp_Vec &du, const gp_Vec &dv) const {
                const gp_XYZ r = p.XYZ() - c;
                const double a = du.Crossed(dv).Magnitude(), x = r.X(), y = r.Y(), z = r.Z();
                return {a, a * x, a * y, a * z, a * x * x, a * y * y, a * z * z, a * x * y, a * x * z, a * y * z};
            }
            // each share's size on a face of this area and size
            static Sums Scale(double area, double size) {
                Sums s;
                for (size_t m = 0; m < s.size(); ++m)
                    s[m] = area * (m == 0 ? 1.0 : m < 4 ? size : size * size);
                return s;
            }
        };

        // the divergence theorem: a solid's volume and its first and second moments about c are integrals over its faces of
        // r.n / 3, x^2 n_x / 2, y^2 n_y / 2, z^2 n_z / 2, x^3 n_x / 3, y^3 n_y / 3, z^3 n_z / 3, x^2 y n_x / 2, x^2 z n_x / 2 and
        // y^2 z n_y / 2 (r = p - c, n = du x dv); the area element first, for the sense of the face's boundary
        struct VolumeMoments {
            using Sums = std::array<double, 11>;
            gp_XYZ c;

            Sums operator()(const gp_Pnt &p, const gp_Vec &du, const gp_Vec &dv) const {
                const gp_XYZ n = du.Crossed(dv).XYZ(), r = p.XYZ() - c;
                const double x = r.X(), y = r.Y(), z = r.Z();
                return {n.Modulus(),           r.Dot(n) / 3.0,        0.5 * x * x * n.X(),       0.5 * y * y * n.Y(),
                        0.5 * z * z * n.Z(),   x * x * x * n.X() / 3.0, y * y * y * n.Y() / 3.0, z * z * z * n.Z() / 3.0,
                        0.5 * x * x * y * n.X(), 0.5 * x * x * z * n.X(), 0.5 * y * y * z * n.Y()};
            }
            static Sums Scale(double area, double size) {
                Sums s;
                for (size_t m = 0; m < s.size(); ++m)
                    s[m] = area * (m == 0 ? 1.0 : m == 1 ? size : m < 5 ? size * size : size * size * size);
                return s;
            }
        };

        // the curve's parameters from a to b, a B-spline's knots between: the adaptive rule starts on each span, as a sharp turn
        // between two of its first points would pass unseen (a cone's ruling drifting in u near the apex: 1.5e-7 of its area)
        std::vector<double> SpansOf(const Handle(Geom2d_Curve) &c, double a, double b) {
            std::vector<double> at{a};
            const Geom2dAdaptor_Curve curve(c);
            if (curve.GetType() == GeomAbs_BSplineCurve) {
                const Handle(Geom2d_BSplineCurve) s = curve.BSpline();
                for (int k = 1; k <= s->NbKnots(); ++k)
                    if (s->Knot(k) > a && s->Knot(k) < b)
                        at.push_back(s->Knot(k));
            }
            at.push_back(b);
            return at;
        }

        // a face's integral of what Integrand gives at each point, by Green's theorem in its (u, v): along its 2D curves, the
        // integral across u from the face's first u, both by adaptive Gauss-Kronrod (7 and 15 points); errors to a relative
        // 1e-12 of each share's size, well below the 1e-10 asked of OCC's rule. The face forward, the sums signed so that its
        // area, the first, is positive
        template <class Integrand>
        class FaceIntegral {
            private:
                using Sums = typename Integrand::Sums;
                // the Kronrod nodes from the middle out, their weights, and the Gauss weights of the even ones
                static constexpr std::array<double, 8> node = {0.0, 0.207784955007898467600689403773245, 0.405845151377397166906606412076961,
                                                              0.586087235467691130294144845693013, 0.741531185599394439863864773280788,
                                                              0.864864423359769072789712788640926, 0.949107912342758524526189684047851,
                                                              0.991455371120812639206854697526329};
                static constexpr std::array<double, 8> kronrod = {0.209482141084727828012999174891714, 0.204432940075298892414161999234649,
                                                                 0.190350578064785409913256402421014, 0.169004726639267902826583426598550,
                                                                 0.140653259715525918745189590510238, 0.104790010322250183839876322541518,
                                                                 0.063092092629978553290700663189204, 0.022935322010529224963732008058970};
                static constexpr std::array<double, 4> gauss = {0.417959183673469387755102040816327, 0.381830050505118944950369775488975,
                                                               0.279705391489276667901467771423780, 0.129484966168869693270611432679082};
                static constexpr int maxDepth = 30;
                static constexpr double relative = 1e-12;
                // the integrand across u (a plane) or v (an extrusion) is a polynomial of degree 3 at most, across u on a surface
                // of revolution (u its angle) a trigonometric one of degree 4 at most: those integrals are exact
                enum class Rule { Adaptive, PolynomialInU, TurnInU, PolynomialInV };

                BRepAdaptor_Surface surface;
                Integrand integrand;
                Rule rule;
                double u0 = 0.0, v0 = 0.0;
                // errors allowed per unit length of u in the integral across
                Sums acrossTol{};

                // a value and a bound of its rounding
                struct Rounded {
                    Sums value{}, rounding{};
                };

                Sums At(double u, double v) const {
                    gp_Pnt p;
                    gp_Vec du, dv;
                    surface.D1(u, v, p, du, dv);
                    return integrand(p, du, dv);
                }

                // tol: the error allowed per unit length of the interval
                // the two rules differ by up to their values' rounding however short the interval (each rule's weights sum to
                // 2): no halving below it (a small face's moments from samples round a whole turn, fuzz seed 8: the whole
                // tree to maxDepth)
                template <class F>
                void Add(F &f, double a, double b, const Sums &tol, int depth, Rounded &sum) const {
                    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
                    Sums k{}, g{}, r{};
                    for (size_t i = 0; i < node.size(); ++i) {
                        const Rounded fx = f(c - h * node[i]);
                        const Rounded fy = i == 0 ? Rounded{} : f(c + h * node[i]);
                        for (size_t m = 0; m < k.size(); ++m) {
                            k[m] += kronrod[i] * (fx.value[m] + fy.value[m]);
                            r[m] += kronrod[i] * (fx.rounding[m] + fy.rounding[m]);
                            if (i % 2 == 0)
                                g[m] += gauss[i / 2] * (fx.value[m] + fy.value[m]);
                        }
                    }
                    bool isCoarse = false;
                    for (size_t m = 0; m < k.size() && !isCoarse; ++m)
                        isCoarse = std::abs(h * (k[m] - g[m])) > std::max(tol[m] * std::abs(b - a), 2.0 * std::abs(h) * r[m]);
                    if (isCoarse && depth < maxDepth) {
                        Add(f, a, c, tol, depth + 1, sum);
                        Add(f, c, b, tol, depth + 1, sum);
                        return;
                    }
                    for (size_t m = 0; m < k.size(); ++m) {
                        sum.value[m] += h * k[m];
                        sum.rounding[m] += std::abs(h) * r[m];
                    }
                }

                // across u from the window's corner to du, at dv from it; the integrand's few products of the point's
                // coordinates and the normal: some eps of each share
                Rounded Across(double du, double dv, const Sums &tol) const {
                    auto f = [&](double s) {
                        Rounded out{At(u0 + s, v0 + dv), {}};
                        for (size_t m = 0; m < out.value.size(); ++m)
                            out.rounding[m] = 4.0 * std::numeric_limits<double>::epsilon() * std::abs(out.value[m]);
                        return out;
                    };
                    Rounded sum;
                    Add(f, 0.0, du, tol, 0, sum);
                    return sum;
                }

                static Rule RuleOf(GeomAbs_SurfaceType type) {
                    switch (type) {
                        case GeomAbs_Plane:
                            return Rule::PolynomialInU;
                        case GeomAbs_Cylinder:
                        case GeomAbs_Cone:
                        case GeomAbs_Sphere:
                        case GeomAbs_Torus:
                        case GeomAbs_SurfaceOfRevolution:
                            return Rule::TurnInU;
                        case GeomAbs_SurfaceOfExtrusion:
                            return Rule::PolynomialInV;
                        default:
                            return Rule::Adaptive;
                    }
                }

                // Gauss-Legendre's 3 points: exact up to degree 5; its rounding 4 eps of its terms' sizes
                template <class F>
                static Rounded Polynomial(F f, double a, double b) {
                    const double c = 0.5 * (a + b), h = 0.5 * (b - a), x = h * std::sqrt(0.6);
                    const Sums l = f(c - x), m = f(c), r = f(c + x);
                    Rounded out;
                    for (size_t k = 0; k < out.value.size(); ++k) {
                        out.value[k] = h * (5.0 * (l[k] + r[k]) + 8.0 * m[k]) / 9.0;
                        out.rounding[k] = 4.0 * std::numeric_limits<double>::epsilon() * std::abs(h) * (5.0 * (std::abs(l[k]) + std::abs(r[k])) + 8.0 * std::abs(m[k])) / 9.0;
                    }
                    return out;
                }

                // 9 samples a turn hold a trigonometric polynomial of degree 4 whole; its antiderivative over length from `from`
                // in closed form
                // the differences of sines and cosines as products: on a face narrow in u the samples round the turn are far
                // larger than the integral (fuzz seed 8: 10 against 3e-13), as differences they left eps of them whatever the
                // stretch. Its rounding: each coefficient n eps of the samples' sizes, the angles' own a few eps of a turn or two
                // more, all over the stretch (|sin kb - sin ka| <= k |b - a|)
                Rounded Turn(double v, double from, double length) const {
                    constexpr int n = 9;
                    std::array<Sums, n> f;
                    for (int j = 0; j < n; ++j)
                        f[(size_t)j] = At(2.0 * std::numbers::pi * j / n, v);
                    const double mid = from + 0.5 * length, half = 0.5 * length;
                    Rounded out;
                    for (size_t m = 0; m < out.value.size(); ++m) {
                        double mean = 0.0, size = 0.0;
                        for (int j = 0; j < n; ++j) {
                            mean += f[(size_t)j][m];
                            size += std::abs(f[(size_t)j][m]);
                        }
                        double sum = mean / n * length;
                        for (int k = 1; k <= 4; ++k) {
                            double ak = 0.0, bk = 0.0;
                            for (int j = 0; j < n; ++j) {
                                const double s = 2.0 * std::numbers::pi * j * k / n;
                                ak += f[(size_t)j][m] * std::cos(s);
                                bk += f[(size_t)j][m] * std::sin(s);
                            }
                            sum += 4.0 / n * (ak * std::cos(k * mid) + bk * std::sin(k * mid)) * std::sin(k * half) / k;
                        }
                        out.value[m] = sum;
                        out.rounding[m] = 8.0 * n * std::numeric_limits<double>::epsilon() * size * std::abs(length);
                    }
                    return out;
                }

                // Green's theorem: across u along the boundary's dv, or across v along its du with the other sign; p the
                // boundary's offset from the window's corner
                Rounded Along(const gp_Pnt2d &p, const gp_Vec2d &d) const {
                    Rounded m;
                    double step = d.Y();
                    switch (rule) {
                        case Rule::PolynomialInU:
                            m = Polynomial([&](double s) { return At(u0 + s, v0 + p.Y()); }, 0.0, p.X());
                            break;
                        case Rule::TurnInU:
                            m = Turn(v0 + p.Y(), u0, p.X());
                            break;
                        case Rule::PolynomialInV:
                            m = Polynomial([&](double t) { return At(u0 + p.X(), v0 + t); }, 0.0, p.Y());
                            step = -d.X();
                            break;
                        case Rule::Adaptive:
                            m = Across(p.X(), p.Y(), acrossTol);
                            break;
                    }
                    for (size_t k = 0; k < m.value.size(); ++k) {
                        m.value[k] *= step;
                        m.rounding[k] *= std::abs(step);
                    }
                    return m;
                }

            public:
                Sums sums{};

                FaceIntegral(const TopoDS_Face &face, const Integrand &integrand)
                    : surface(face), integrand(integrand), rule(RuleOf(surface.GetType())) {
                    const TopoDS_Face forward = TopoDS::Face(face.Oriented(TopAbs_FORWARD));
                    double u1, v1;
                    BRepTools::UVBounds(forward, u0, u1, v0, v1);
                    Bnd_Box box;
                    BRepBndLib::Add(face, box);
                    const double size = std::max(1.0, gp_Pnt(box.CornerMin()).Distance(gp_Pnt(integrand.c)) + std::sqrt(box.SquareExtent()));
                    // a first look at the face's size: one rule across u at its middle v, unrefined
                    Sums none;
                    none.fill(1e300);
                    const double area = std::max(std::abs(Across(u1 - u0, 0.5 * (v1 - v0), none).value[0]) * (v1 - v0), 1e-300);
                    const Sums scale = Integrand::Scale(area, size);
                    std::vector<TopoDS_Edge> edges;
                    for (TopExp_Explorer x(forward, TopAbs_EDGE); x.More(); x.Next())
                        edges.push_back(TopoDS::Edge(x.Current()));
                    for (size_t m = 0; m < scale.size(); ++m)
                        acrossTol[m] = relative * scale[m] / std::max((u1 - u0) * (v1 - v0), 1e-300);
                    Rounded total;
                    for (const TopoDS_Edge &e : edges) {
                        double a, b;
                        // the boundary as offsets from the window's corner, each pole's difference rounded once: a face far from
                        // its parameters' origin had its points and tangents only to eps of their size, 1e-12 of the face (strips
                        // 1.4e-4 wide at u 2 pi, 4e-4 tall at v 6.3: fuzz seeds 109, 119), the rules' difference above its target
                        // to maxDepth all along
                        const Handle(Geom2d_Curve) c =
                            Handle(Geom2d_Curve)::DownCast(BRep_Tool::CurveOnSurface(e, forward, a, b)->Translated(gp_Vec2d(-u0, -v0)));
                        const double sense = e.Orientation() == TopAbs_REVERSED ? -1.0 : 1.0;
                        auto along = [&](double t) {
                            gp_Pnt2d p;
                            gp_Vec2d d;
                            c->D1(t, p, d);
                            Rounded m = Along(p, d);
                            for (double &x : m.value)
                                x *= sense;
                            return m;
                        };
                        Sums alongTol;
                        for (size_t m = 0; m < scale.size(); ++m)
                            alongTol[m] = relative * scale[m] / ((double)edges.size() * std::max(b - a, 1e-300));
                        const std::vector<double> at = SpansOf(c, a, b);
                        for (size_t k = 0; k + 1 < at.size(); ++k)
                            Add(along, at[k], at[k + 1], alongTol, 0, total);
                    }
                    sums = total.value;
                    if (sums[0] < 0.0)
                        for (double &x : sums)
                            x = -x;
                }
        };

        class FaceProps : public GProp_GProps {
            public:
                explicit FaceProps(const TopoDS_Face &face) {
                    const AreaMoments::Sums s = FaceIntegral<AreaMoments>(face, AreaMoments{}).sums;
                    dim = s[0];
                    g = gp_Pnt(s[1] / s[0], s[2] / s[0], s[3] / s[0]);
                    inertia = gp_Mat(gp_XYZ(s[5] + s[6], -s[7], -s[8]), gp_XYZ(-s[7], s[4] + s[6], -s[9]), gp_XYZ(-s[8], -s[9], s[4] + s[5]));
                }
        };

        // the volume, centre and inertia of solids from their faces, integrated about the centre of their box (a part far from
        // the origin keeps its digits), the inertia then about the origin as OCC keeps it; a face two glued solids share
        // counts for each, outward from each
        class SolidProps : public GProp_GProps {
            public:
                explicit SolidProps(const TopoDS_Shape &solids) {
                    Bnd_Box box;
                    BRepBndLib::Add(solids, box);
                    const gp_XYZ c = 0.5 * (box.CornerMin().XYZ() + box.CornerMax().XYZ());
                    VolumeMoments::Sums s{};
                    for (TopExp_Explorer f(solids, TopAbs_FACE); f.More(); f.Next()) {
                        const VolumeMoments::Sums share = FaceIntegral<VolumeMoments>(TopoDS::Face(f.Current()), VolumeMoments{c}).sums;
                        const double sense = f.Current().Orientation() == TopAbs_REVERSED ? -1.0 : 1.0;
                        for (size_t m = 1; m < s.size(); ++m)
                            s[m] += sense * share[m];
                    }
                    const double v = s[1], cx = c.X(), cy = c.Y(), cz = c.Z();
                    const double xx = s[5] + 2.0 * cx * s[2] + cx * cx * v, yy = s[6] + 2.0 * cy * s[3] + cy * cy * v,
                                 zz = s[7] + 2.0 * cz * s[4] + cz * cz * v, xy = s[8] + cx * s[3] + cy * s[2] + cx * cy * v,
                                 xz = s[9] + cx * s[4] + cz * s[2] + cx * cz * v, yz = s[10] + cy * s[4] + cz * s[3] + cy * cz * v;
                    dim = v;
                    g = gp_Pnt(c + gp_XYZ(s[2], s[3], s[4]) / v);
                    inertia = gp_Mat(gp_XYZ(yy + zz, -xy, -xz), gp_XYZ(-xy, xx + zz, -yz), gp_XYZ(-xz, -yz, xx + yy));
                }
        };

        bool HasCurvesOnSurface(const TopoDS_Shape &face) {
            for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next()) {
                double a, b;
                if (BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Current()), TopoDS::Face(face), a, b).IsNull())
                    return false;
            }
            return true;
        }

        // the solids alone where the shape holds faces besides them (Glue's compound holds a glued sheet again, beside the
        // solid that shares its faces): OCC would measure a volume for them
        TopoDS_Shape SolidsOf(const TopoDS_Shape &s) {
            if (!TopExp_Explorer(s, TopAbs_FACE, TopAbs_SOLID).More())
                return s;
            BRep_Builder builder;
            TopoDS_Compound solids;
            builder.MakeCompound(solids);
            for (TopExp_Explorer x(s, TopAbs_SOLID); x.More(); x.Next())
                builder.Add(solids, x.Current());
            return solids;
        }

        // OCC measures a face's part of a volume from the face's own location, so a volume is not a sum over OCC's faces: a
        // shape with any other surface goes whole to planex's integrals, to OCC's adaptive rule where a face lacks a curve on
        // its surface; a face two glued solids share counts for each
        GProp_GProps VolumeProps(const TopoDS_Shape &s) {
            const TopoDS_Shape solids = SolidsOf(s);
            std::vector<TopoDS_Shape> faces;
            for (TopExp_Explorer f(solids, TopAbs_FACE); f.More(); f.Next())
                faces.push_back(f.Current());
            GProp_GProps p;
            if (AllExactByDefault(faces) && !PlanexIntegrals())
                BRepGProp::VolumeProperties(solids, p);
            else if (std::ranges::all_of(faces, HasCurvesOnSurface))
                p = SolidProps(solids);
            else
                BRepGProp::VolumeProperties(solids, p, adaptiveError);
            return p;
        }

        // a face once, however many solids share it; areas and their moments add up face by face: OCC's default rule where it
        // is exact, else planex's integrals (OCC's adaptive rule reported an error of 1e-16 and missed by 0.7 % on a face of
        // an extruded ellipse), OCC's adaptive rule where a face lacks a curve on its surface
        GProp_GProps SurfaceProps(const TopoDS_Shape &s) {
            TopTools_IndexedMapOfShape unique;
            TopExp::MapShapes(s, TopAbs_FACE, unique);
            std::vector<TopoDS_Shape> faces;
            for (int i = 1; i <= unique.Extent(); ++i)
                faces.push_back(unique(i));
            GProp_GProps all;
            if (AllExactByDefault(faces) && !PlanexIntegrals()) {
                BRepGProp::SurfaceProperties(s, all, true);
                return all;
            }
            for (const TopoDS_Shape &f : faces) {
                GProp_GProps p;
                if (IsExactByDefault(f) && !PlanexIntegrals())
                    BRepGProp::SurfaceProperties(f, p);
                else if (HasCurvesOnSurface(f))
                    p = FaceProps(TopoDS::Face(f));
                else
                    BRepGProp::SurfaceProperties(f, p, adaptiveError);
                all.Add(p);
            }
            return all;
        }

        // an edge once, however many faces it bounds
        GProp_GProps LinearProps(const TopoDS_Shape &s) {
            GProp_GProps p;
            BRepGProp::LinearProperties(s, p, true);
            return p;
        }

        // by TopAbs_ShapeEnum's order
        std::string TypeOf(const TopoDS_Shape &given) {
            constexpr const char *words[] = {"compound", "compsolid", "solid", "shell", "face", "wire", "edge", "point"};
            const TopoDS_Shape s = Unwrapped(given);
            if (s.ShapeType() == TopAbs_FACE)
                return SurfaceKind(TopoDS::Face(s));
            if (s.ShapeType() == TopAbs_EDGE)
                return CurveKind(TopoDS::Edge(s));
            return words[s.ShapeType()];
        }

        std::array<Vector3, 2> AxisOf(const gp_Ax1 &a) { return {Vector3Of(a.Location().XYZ()), Vector3Of(a.Direction().XYZ())}; }

        // a line from its start to its end as the edge runs; a circle or arc its center, radius, swept angle and axis
        void EdgeGeometry(const TopoDS_Edge &e, Measured3 &m) {
            const BRepAdaptor_Curve c(e);
            if (c.GetType() == GeomAbs_Line) {
                const gp_Pnt a = BRep_Tool::Pnt(TopExp::FirstVertex(e, true)), b = BRep_Tool::Pnt(TopExp::LastVertex(e, true));
                m.direction = Vector3Of(gp_Dir(gp_Vec(a, b)).XYZ());
            } else if (c.GetType() == GeomAbs_Circle) {
                const gp_Circ circle = c.Circle();
                m.center = Vector3Of(circle.Location().XYZ());
                m.radius = circle.Radius();
                m.angle = Degrees(std::min(c.LastParameter() - c.FirstParameter(), 2.0 * std::numbers::pi));
                m.axis = AxisOf(circle.Axis());
            }
        }

        // a plane's normal points out of the material as the face is oriented
        void FaceGeometry(const TopoDS_Face &f, Measured3 &m) {
            const BRepAdaptor_Surface s(f, false);
            switch (s.GetType()) {
                case GeomAbs_Plane: {
                    const gp_Dir n = OutwardNormalOf(s.Plane(), f);
                    m.normal = Vector3Of(n.XYZ());
                    break;
                }
                case GeomAbs_Cylinder:
                    m.axis = AxisOf(s.Cylinder().Axis());
                    m.radius = s.Cylinder().Radius();
                    break;
                case GeomAbs_Cone:
                    m.axis = AxisOf(s.Cone().Axis());
                    m.radius = s.Cone().RefRadius();
                    m.halfAngle = Degrees(std::abs(s.Cone().SemiAngle()));
                    break;
                case GeomAbs_Sphere:
                    m.axis = AxisOf(s.Sphere().Position().Axis());
                    m.radius = s.Sphere().Radius();
                    break;
                case GeomAbs_Torus:
                    m.axis = AxisOf(s.Torus().Axis());
                    m.radius = s.Torus().MajorRadius();
                    m.radius2 = s.Torus().MinorRadius();
                    break;
                default:
                    break;
            }
        }

        // the second moments in the plane about the centre from OCC's inertia about it: J = tr(I) / 2 - I
        Section SectionIn(const GProp_GProps &p, const AxisSystem &axes) {
            const gp_Mat inertia = p.MatrixOfInertia();
            const double half = 0.5 * (inertia(1, 1) + inertia(2, 2) + inertia(3, 3));
            const auto second = [&](const Vector3 &a, const Vector3 &b) {
                const double x[3] = {a.x, a.y, a.z}, y[3] = {b.x, b.y, b.z};
                double j = half * Dot(a, b);
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        j -= x[r] * inertia(r + 1, c + 1) * y[c];
                return j;
            };
            MassProps m;
            m.mass = p.Mass();
            m.juu = second(axes.XDirection(), axes.XDirection());
            m.jvv = second(axes.YDirection(), axes.YDirection());
            m.juv = second(axes.XDirection(), axes.YDirection());
            return SectionOf(m);
        }

        std::optional<Vector3> DirectionOf(const Measured3 &m) {
            if (m.direction)
                return m.direction;
            if (m.normal)
                return m.normal;
            if (m.axis)
                return (*m.axis)[1];
            return std::nullopt;
        }

        Measured3 GeometryOf(const TopoDS_Shape &s) {
            Measured3 m;
            if (s.ShapeType() == TopAbs_EDGE)
                EdgeGeometry(TopoDS::Edge(s), m);
            else if (s.ShapeType() == TopAbs_FACE)
                FaceGeometry(TopoDS::Face(s), m);
            return m;
        }

    }

    // a timing trial: also the faces OCC's default rule is exact on by planex's integrals
    bool &PlanexIntegrals() {
        static bool on = false;
        return on;
    }

    // 0 where OCC's Gauss rule is exact on every face, else its adaptive rule's
    double MassRelativeError(const TopoDS_Shape &s) {
        std::vector<TopoDS_Shape> faces;
        for (TopExp_Explorer f(s, TopAbs_FACE); f.More(); f.Next())
            faces.push_back(f.Current());
        return AllExactByDefault(faces) ? 0.0 : adaptiveError;
    }

    // OCC's default rule is not exact on every curved analytic face (a box's face dented by a sphere: 3e-10 of the volume
    // between its pieces and the merged face): both by the adaptive rule, the same within twice its bound and slack
    bool IsSameMassByAdaptiveRule(const TopoDS_Shape &a, const TopoDS_Shape &b, double slack) {
        const auto Adaptive = [](const TopoDS_Shape &s) {
            GProp_GProps p;
            if (TopExp_Explorer(s, TopAbs_SOLID).More())
                BRepGProp::VolumeProperties(SolidsOf(s), p, adaptiveError);
            else
                BRepGProp::SurfaceProperties(s, p, adaptiveError);
            return p.Mass();
        };
        const double ma = Adaptive(a), mb = Adaptive(b);
        return std::abs(mb - ma) <= Tol(std::abs(ma)) + 2.0 * adaptiveError * std::abs(ma) + slack;
    }

    // an empty shape (the common part of parts apart) has mass 0 at the origin, OCC's properties of nothing
    Mass3 MassOf(const TopoDS_Shape &s) {
        GProp_GProps p;
        if (TopExp_Explorer(s, TopAbs_SOLID).More())
            p = VolumeProps(s);
        else if (TopExp_Explorer(s, TopAbs_FACE).More())
            p = SurfaceProps(s);
        else if (TopExp_Explorer(s, TopAbs_EDGE).More())
            p = LinearProps(s);
        else if (const TopExp_Explorer v(s, TopAbs_VERTEX); v.More())
            return {0.0, Vector3Of(BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).XYZ())};
        return {p.Mass(), Vector3Of(p.CentreOfMass().XYZ())};
    }

    // an arc's or circle's; none for another curve
    std::optional<double> RadiusOf(const TopoDS_Edge &e) {
        const BRepAdaptor_Curve c(e);
        if (c.GetType() != GeomAbs_Circle)
            return std::nullopt;
        return c.Circle().Radius();
    }

    // the center and inertia of the volume, without solids of the area, without faces of the length
    Measured3 MeasureOf(const TopoDS_Shape &s) {
        Measured3 m = GeometryOf(s);
        const std::optional<Vector3> circleCenter = m.radius && s.ShapeType() == TopAbs_EDGE ? std::optional<Vector3>(m.center) : std::nullopt;
        m.type = TypeOf(s);
        m.solids = CountOf(s, TopAbs_SOLID);
        m.faces = CountOf(s, TopAbs_FACE);
        m.edges = CountOf(s, TopAbs_EDGE);
        m.box = BoundsOf(s);
        if (s.ShapeType() == TopAbs_VERTEX) {
            m.center = Vector3Of(BRep_Tool::Pnt(TopoDS::Vertex(s)).XYZ());
            return m;
        }
        GProp_GProps volume, surface, linear;
        if (m.solids)
            m.volume = (volume = VolumeProps(s)).Mass();
        if (m.faces)
            m.area = (surface = SurfaceProps(s)).Mass();
        if (m.edges)
            m.length = (linear = LinearProps(s)).Mass();
        const GProp_GProps &main = m.solids ? volume : m.faces ? surface : linear;
        m.center = circleCenter ? *circleCenter : Vector3Of(main.CentreOfMass().XYZ());
        const gp_Mat inertia = main.MatrixOfInertia();
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                m.inertia[(size_t)r][(size_t)c] = inertia(r + 1, c + 1);
        if (m.normal)
            m.section = SectionIn(surface, SketchAxes(s, std::nullopt, std::nullopt, "Measure"));
        return m;
    }

    // the angle between the two directions (a line's, a plane's normal, an axis) folded to [0, 90] degrees, a line's to a
    // plane the angle to the plane itself; the distance between two axes along their common normal, between parallel
    // ones across
    Between3 BetweenOf(const TopoDS_Shape &a, const TopoDS_Shape &b) {
        const Nearest3 n = NearestOCC(a, b);
        Between3 out{n.d, Vector3Of(n.a.XYZ()), Vector3Of(n.b.XYZ()), std::nullopt, std::nullopt};
        const Measured3 ga = GeometryOf(a), gb = GeometryOf(b);
        if (const std::optional<Vector3> da = DirectionOf(ga), db = DirectionOf(gb); da && db) {
            const double between = Degrees(std::acos(std::min(1.0, std::abs(Dot(*da, *db)))));
            out.angle = ga.normal.has_value() != gb.normal.has_value() ? 90.0 - between : between;
        }
        if (ga.axis && gb.axis) {
            const gp_Lin la(gp_Pnt(ToOCC((*ga.axis)[0])), gp_Dir(ToOCC((*ga.axis)[1]))), lb(gp_Pnt(ToOCC((*gb.axis)[0])), gp_Dir(ToOCC((*gb.axis)[1])));
            out.axisDistance = la.Distance(lb);
        }
        return out;
    }

    // an empty shape's box at the origin, as its mass and center
    std::array<Vector3, 2> BoundsOf(const TopoDS_Shape &s) {
        Bnd_Box box;
        BRepBndLib::AddOptimal(s, box, false, false);
        if (box.IsVoid())
            return {};
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        return {Vector3{x0, y0, z0}, Vector3{x1, y1, z1}};
    }

    int CountOf(const TopoDS_Shape &s, TopAbs_ShapeEnum kind) {
        TopTools_IndexedMapOfShape all;
        TopExp::MapShapes(s, kind, all);
        return all.Extent();
    }

    Vector3 MidpointOf(const TopoDS_Edge &e) {
        const BRepAdaptor_Curve c(e);
        const GCPnts_AbscissaPoint half(c, 0.5 * GCPnts_AbscissaPoint::Length(c), c.FirstParameter());
        return Vector3Of(c.Value(half.Parameter()).XYZ());
    }

    // by GeomAbs_SurfaceType's order
    const char *SurfaceKind(const TopoDS_Face &f) {
        constexpr const char *kinds[] = {"plane", "cylinder", "cone", "sphere", "torus", "bezier",
                                         "bspline", "revolution", "extrusion", "offset", "other"};
        return kinds[BRepAdaptor_Surface(f, false).GetType()];
    }

    // by GeomAbs_CurveType's order; a circle that does not close is an arc
    const char *CurveKind(const TopoDS_Edge &e) {
        constexpr const char *kinds[] = {"line", "circle", "ellipse", "hyperbola", "parabola", "bezier", "bspline", "offset", "other"};
        const BRepAdaptor_Curve c(e);
        return c.GetType() == GeomAbs_Circle && !BRep_Tool::IsClosed(e) ? "arc" : kinds[c.GetType()];
    }

}
