// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/measure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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

        // OCC's adaptive rule reports an error of 1e-16 on these and misses by 0.7 % on a face of an extruded ellipse, by 2e-5
        // on its B-spline form (a curved mesh and the ellipse's perimeter agree)
        bool IsMissedByOcc(const TopoDS_Shape &face) {
            const GeomAbs_SurfaceType type = BRepAdaptor_Surface(TopoDS::Face(face), false).GetType();
            return type == GeomAbs_SurfaceOfExtrusion || type == GeomAbs_BSplineSurface || type == GeomAbs_BezierSurface;
        }

        // the area, its first moments and its second moments about the origin
        using Moments = std::array<double, 10>;

        // a face's area, centre and inertia by Green's theorem in its (u, v): along its 2D curves, the integral across u from the
        // face's first u, both by adaptive Gauss-Kronrod (7 and 15 points); errors to a relative 1e-12 of the face's area times
        // its size to each moment's power, well below the 1e-10 asked of OCC's rule
        class FaceProps : public GProp_GProps {
            private:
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

                BRepAdaptor_Surface surface;
                double u0 = 0.0;
                // errors allowed per unit length of u in the integral across, the size of each moment's share
                Moments acrossTol{};
                Moments scale{};

                Moments Integrand(double u, double v) const {
                    gp_Pnt p;
                    gp_Vec du, dv;
                    surface.D1(u, v, p, du, dv);
                    const double a = du.Crossed(dv).Magnitude(), x = p.X(), y = p.Y(), z = p.Z();
                    return {a, a * x, a * y, a * z, a * x * x, a * y * y, a * z * z, a * x * y, a * x * z, a * y * z};
                }

                // tol: the error allowed per unit length of the interval
                template <class F>
                void Add(F &f, double a, double b, const Moments &tol, int depth, Moments &sum) const {
                    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
                    Moments k{}, g{};
                    for (size_t i = 0; i < node.size(); ++i) {
                        const Moments fx = f(c - h * node[i]);
                        const Moments fy = i == 0 ? Moments{} : f(c + h * node[i]);
                        for (size_t m = 0; m < k.size(); ++m) {
                            k[m] += kronrod[i] * (fx[m] + fy[m]);
                            if (i % 2 == 0)
                                g[m] += gauss[i / 2] * (fx[m] + fy[m]);
                        }
                    }
                    bool isCoarse = false;
                    for (size_t m = 0; m < k.size() && !isCoarse; ++m)
                        isCoarse = std::abs(h * (k[m] - g[m])) > tol[m] * std::abs(b - a);
                    if (isCoarse && depth < maxDepth) {
                        Add(f, a, c, tol, depth + 1, sum);
                        Add(f, c, b, tol, depth + 1, sum);
                        return;
                    }
                    for (size_t m = 0; m < k.size(); ++m)
                        sum[m] += h * k[m];
                }

                Moments Across(double u, double v, const Moments &tol) const {
                    auto f = [&](double s) { return Integrand(s, v); };
                    Moments sum{};
                    Add(f, u0, u, tol, 0, sum);
                    return sum;
                }

            public:
                explicit FaceProps(const TopoDS_Face &face) : surface(face) {
                    const TopoDS_Face forward = TopoDS::Face(face.Oriented(TopAbs_FORWARD));
                    double u1, v0, v1;
                    BRepTools::UVBounds(forward, u0, u1, v0, v1);
                    Bnd_Box box;
                    BRepBndLib::Add(face, box);
                    const double size = std::max(1.0, gp_Pnt(box.CornerMin()).Distance(gp::Origin()) + std::sqrt(box.SquareExtent()));
                    // a first look at the face's size: one rule across u at its middle v, unrefined
                    Moments none;
                    none.fill(1e300);
                    const double area = std::max(std::abs(Across(u1, 0.5 * (v0 + v1), none)[0]) * (v1 - v0), 1e-300);
                    for (size_t m = 0; m < scale.size(); ++m)
                        scale[m] = area * (m == 0 ? 1.0 : m < 4 ? size : size * size);
                    std::vector<TopoDS_Edge> edges;
                    for (TopExp_Explorer x(forward, TopAbs_EDGE); x.More(); x.Next())
                        edges.push_back(TopoDS::Edge(x.Current()));
                    for (size_t m = 0; m < scale.size(); ++m)
                        acrossTol[m] = relative * scale[m] / std::max((u1 - u0) * (v1 - v0), 1e-300);
                    Moments sum{};
                    for (const TopoDS_Edge &e : edges) {
                        double a, b;
                        const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(e, forward, a, b);
                        const double sense = e.Orientation() == TopAbs_REVERSED ? -1.0 : 1.0;
                        auto along = [&](double t) {
                            gp_Pnt2d p;
                            gp_Vec2d d;
                            c->D1(t, p, d);
                            Moments m = Across(p.X(), p.Y(), acrossTol);
                            for (double &x : m)
                                x *= sense * d.Y();
                            return m;
                        };
                        Moments alongTol;
                        for (size_t m = 0; m < scale.size(); ++m)
                            alongTol[m] = relative * scale[m] / ((double)edges.size() * std::max(b - a, 1e-300));
                        Add(along, a, b, alongTol, 0, sum);
                    }
                    const double sign = sum[0] < 0.0 ? -1.0 : 1.0;
                    dim = sign * sum[0];
                    g = gp_Pnt(sum[1] / sum[0], sum[2] / sum[0], sum[3] / sum[0]);
                    const double xx = sign * sum[4], yy = sign * sum[5], zz = sign * sum[6], xy = sign * sum[7], xz = sign * sum[8], yz = sign * sum[9];
                    inertia = gp_Mat(gp_XYZ(yy + zz, -xy, -xz), gp_XYZ(-xy, xx + zz, -yz), gp_XYZ(-xz, -yz, xx + yy));
                }
        };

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

        // OCC measures a face's part of a volume from the face's own location, so a volume is not a sum over faces: a shape
        // with any other surface goes in one call by the adaptive rule; a face two glued solids share counts for each
        GProp_GProps VolumeProps(const TopoDS_Shape &s) {
            const TopoDS_Shape solids = SolidsOf(s);
            std::vector<TopoDS_Shape> faces;
            for (TopExp_Explorer f(solids, TopAbs_FACE); f.More(); f.Next())
                faces.push_back(f.Current());
            GProp_GProps p;
            if (AllExactByDefault(faces))
                BRepGProp::VolumeProperties(solids, p);
            else
                BRepGProp::VolumeProperties(solids, p, adaptiveError);
            return p;
        }

        // a face once, however many solids share it; areas and their moments add up face by face, each by its rule
        GProp_GProps SurfaceProps(const TopoDS_Shape &s) {
            TopTools_IndexedMapOfShape unique;
            TopExp::MapShapes(s, TopAbs_FACE, unique);
            std::vector<TopoDS_Shape> faces;
            for (int i = 1; i <= unique.Extent(); ++i)
                faces.push_back(unique(i));
            GProp_GProps all;
            if (AllExactByDefault(faces)) {
                BRepGProp::SurfaceProperties(s, all, true);
                return all;
            }
            for (const TopoDS_Shape &f : faces) {
                GProp_GProps p;
                if (IsExactByDefault(f))
                    BRepGProp::SurfaceProperties(f, p);
                else if (IsMissedByOcc(f))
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

        int CountOf(const TopoDS_Shape &s, TopAbs_ShapeEnum kind) {
            TopTools_IndexedMapOfShape all;
            TopExp::MapShapes(s, kind, all);
            return all.Extent();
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
