// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/guidedloft.hpp"

#include <stdexcept>
#include <string>

#include <Standard_Version.hxx>

#if OCC_VERSION_MAJOR >= 8
#include <algorithm>
#include <optional>
#include <utility>

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <GeomConvert.hxx>
#include <GeomConvert_ApproxCurve.hxx>
#include <GeomConvert_CompCurveToBSplineCurve.hxx>
#include <GeomFill_Gordon.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <NCollection_Array1.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/boundaryface.hpp"
#include "planex/integrations/netgenocc/closedsurface.hpp"
#include "planex/integrations/netgenocc/compound.hpp"
#include "planex/integrations/netgenocc/joined.hpp"
#include "planex/integrations/netgenocc/prism.hpp"
#endif

namespace planex2d {

#if OCC_VERSION_MAJOR < 8
    TopoDS_Shape GuidedLoft(const std::vector<TopoDS_Shape> &, const std::vector<TopoDS_Wire> &, bool) {
        throw std::invalid_argument(std::string("MultiSections(guides=): guides need OpenCASCADE 8; this build has OpenCASCADE ") +
                                    OCC_VERSION_COMPLETE);
    }
#else
    namespace {

        using Curves = std::vector<occ::handle<Geom_BSplineCurve>>;
        using Spans = std::vector<std::pair<double, double>>;

        occ::handle<Geom_BSplineCurve> CurveOf(const TopoDS_Shape &wire, double tol) {
            GeomConvert_CompCurveToBSplineCurve joined;
            for (BRepTools_WireExplorer e(TopoDS::Wire(wire)); e.More(); e.Next()) {
                double first, last;
                const occ::handle<Geom_Curve> c = BRep_Tool::Curve(e.Current(), first, last);
                const occ::handle<Geom_BSplineCurve> piece = GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(c, first, last));
                if (e.Current().Orientation() == TopAbs_REVERSED)
                    piece->Reverse();
                joined.Add(piece, tol, true);
            }
            return joined.BSplineCurve();
        }

        bool IsRational(const Curves &curves) {
            for (const occ::handle<Geom_BSplineCurve> &c : curves)
                if (c->IsRational())
                    return true;
            return false;
        }

        // OCC 8.0.1's exact product of two rational families misses its curves without a word; degree 5 and C2 as OCC's
        // own approximations
        void MakePolynomial(Curves &curves, double tol) {
            for (occ::handle<Geom_BSplineCurve> &c : curves)
                if (c->IsRational()) {
                    GeomConvert_ApproxCurve approx(c, tol, GeomAbs_C2, 1000, 5);
                    if (!approx.HasResult())
                        throw std::runtime_error("MultiSections(guides=): OCC could not convert a guide into a polynomial spline");
                    c = approx.Curve();
                }
        }

        occ::handle<Geom_BSplineSurface> GordonSurface(const Curves &sections, const Curves &guides, double tol) {
            NCollection_Array1<occ::handle<Geom_Curve>> p(1, (int)sections.size()), g(1, (int)guides.size());
            for (size_t i = 0; i < sections.size(); ++i)
                p((int)i + 1) = sections[i];
            for (size_t i = 0; i < guides.size(); ++i)
                g((int)i + 1) = guides[i];
            GeomFill_Gordon gordon;
            gordon.Init(p, g, tol);
            gordon.Perform();
            if (gordon.Status() == GeomFill_Gordon::ResultStatus::IntersectionFailed)
                throw std::invalid_argument("MultiSections(guides=): every guide must cross every section");
            if (!gordon.IsDone())
                throw std::invalid_argument("MultiSections(guides=): OCC cannot build a surface through the sections and the guides");
            return gordon.Surface();
        }

        double Miss(ShapeAnalysis_Surface &surface, const TopoDS_Shape &wire, double tol) {
            double off = 0.0;
            for (TopExp_Explorer e(wire, TopAbs_EDGE); e.More(); e.Next()) {
                const BRepAdaptor_Curve c(TopoDS::Edge(e.Current()));
                for (int i = 0; i <= 20; ++i) {
                    surface.ValueOfUV(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * i / 20.0), tol);
                    off = std::max(off, surface.Gap());
                }
            }
            return off;
        }

        void CheckMisses(const occ::handle<Geom_BSplineSurface> &s, const std::vector<TopoDS_Shape> &sections,
                         const std::vector<TopoDS_Wire> &guides, double tol) {
            ShapeAnalysis_Surface surface(s);
            const auto check = [&](const TopoDS_Shape &wire, const std::string &what) {
                if (const double off = Miss(surface, wire, tol); off > tol)
                    throw std::runtime_error("MultiSections(guides=): the surface misses " + what + " by " + NumberText(off, 3) + " (tol " +
                                             NumberText(tol, 3) + "); OCC could not build it exactly");
            };
            for (size_t i = 0; i < sections.size(); ++i)
                check(sections[i], "section " + std::to_string(i + 1));
            for (size_t i = 0; i < guides.size(); ++i)
                check(guides[i], "guide " + std::to_string(i + 1));
        }

        Spans Between(std::vector<double> creases, double first, double last, bool periodic) {
            if (creases.empty())
                return {{first, last}};
            if (periodic)
                creases.push_back(creases.front() + (last - first));
            else {
                creases.insert(creases.begin(), first);
                creases.push_back(last);
            }
            Spans out;
            for (size_t k = 0; k + 1 < creases.size(); ++k)
                out.push_back({creases[k], creases[k + 1]});
            return out;
        }

        // the selections' tangency limit; a circle's rational spline has knots of full multiplicity where it is smooth
        constexpr double creaseAngle = 1e-4;

        bool TurnsAtU(const occ::handle<Geom_BSplineSurface> &s, double u) {
            double u0, u1, v0, v1;
            s->Bounds(u0, u1, v0, v1);
            const double d = 1e-7 * (u1 - u0);
            for (int k = 0; k < 5; ++k) {
                gp_Pnt p;
                gp_Vec before, after, along;
                const double v = v0 + (v1 - v0) * (0.1 + 0.2 * k);
                s->D1(u - d, v, p, before, along);
                s->D1(u + d, v, p, after, along);
                if (before.Angle(after) > creaseAngle)
                    return true;
            }
            return false;
        }

        bool TurnsAtV(const occ::handle<Geom_BSplineSurface> &s, double v) {
            double u0, u1, v0, v1;
            s->Bounds(u0, u1, v0, v1);
            const double d = 1e-7 * (v1 - v0);
            for (int k = 0; k < 5; ++k) {
                gp_Pnt p;
                gp_Vec before, after, across;
                const double u = u0 + (u1 - u0) * (0.1 + 0.2 * k);
                s->D1(u, v - d, p, across, before);
                s->D1(u, v + d, p, across, after);
                if (before.Angle(after) > creaseAngle)
                    return true;
            }
            return false;
        }

        // a crease sits on a knot of full multiplicity; a periodic knot vector's last knot is its first one period on
        Spans USpans(const occ::handle<Geom_BSplineSurface> &s) {
            std::vector<double> creases;
            for (int i = s->IsUPeriodic() ? 1 : 2; i < s->NbUKnots(); ++i)
                if (s->UMultiplicity(i) >= s->UDegree() && TurnsAtU(s, s->UKnot(i)))
                    creases.push_back(s->UKnot(i));
            double u0, u1, v0, v1;
            s->Bounds(u0, u1, v0, v1);
            return Between(creases, u0, u1, s->IsUPeriodic());
        }

        Spans VSpans(const occ::handle<Geom_BSplineSurface> &s) {
            std::vector<double> creases;
            for (int i = s->IsVPeriodic() ? 1 : 2; i < s->NbVKnots(); ++i)
                if (s->VMultiplicity(i) >= s->VDegree() && TurnsAtV(s, s->VKnot(i)))
                    creases.push_back(s->VKnot(i));
            double u0, u1, v0, v1;
            s->Bounds(u0, u1, v0, v1);
            return Between(creases, v0, v1, s->IsVPeriodic());
        }

        // a section's edge names the faces that run through it, as a loft's generated faces
        void MergeSectionProperties(const std::vector<TopoDS_Shape> &faces, const std::vector<TopoDS_Shape> &sections, double tol) {
            for (const TopoDS_Shape &s : sections)
                for (TopExp_Explorer e(s, TopAbs_EDGE); e.More(); e.Next()) {
                    if (!netgen::OCCGeometry::HaveProperties(e.Current()))
                        continue;
                    const BRepAdaptor_Curve c(TopoDS::Edge(e.Current()));
                    const TopoDS_Shape mid = BRepBuilderAPI_MakeVertex(c.Value(0.5 * (c.FirstParameter() + c.LastParameter()))).Vertex();
                    for (const TopoDS_Shape &f : faces)
                        if (BRepExtrema_DistShapeShape(mid, f).Value() <= tol)
                            MergeProperties(e.Current(), f);
                }
        }

        TopoDS_Shape Skin(const occ::handle<Geom_BSplineSurface> &s, const std::vector<TopoDS_Shape> &sections, double tol) {
            std::vector<TopoDS_Shape> faces;
            for (const auto &[u0, u1] : USpans(s))
                for (const auto &[v0, v1] : VSpans(s))
                    faces.push_back(BRepBuilderAPI_MakeFace(s, u0, u1, v0, v1, tol).Face());
            MergeSectionProperties(faces, sections, tol);
            return SewnFaces(faces, tol);
        }

    }

    TopoDS_Shape GuidedLoft(const std::vector<TopoDS_Shape> &sections, const std::vector<TopoDS_Wire> &guides, bool solid) {
        std::vector<TopoDS_Shape> all(sections);
        all.insert(all.end(), guides.begin(), guides.end());
        // the loft's own tolerance (OCC's ThruSections) as a share of the network's size
        const double tol = BoundaryTol(OneOrCompound(all), std::nullopt, 1e-6);
        Curves sectionCurves, guideCurves;
        for (const TopoDS_Shape &s : sections)
            sectionCurves.push_back(CurveOf(s, tol));
        for (const TopoDS_Wire &g : guides)
            guideCurves.push_back(CurveOf(g, tol));
        if (IsRational(sectionCurves) && IsRational(guideCurves))
            MakePolynomial(guideCurves, 0.1 * tol);
        const occ::handle<Geom_BSplineSurface> surface = GordonSurface(sectionCurves, guideCurves, tol);
        CheckMisses(surface, sections, guides, tol);
        const TopoDS_Shape skin = Skin(surface, sections, tol);
        return solid ? TopoDS_Shape(ClosedSurface(skin, "MultiSections")) : skin;
    }
#endif

}
