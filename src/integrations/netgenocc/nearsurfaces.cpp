// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/nearsurfaces.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepTools.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <Geom_Surface.hxx>
#include <Precision.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>

#include "planex/core/timer.hpp"
#include "planex/integrations/netgenocc/onesurface.hpp"

namespace planex2d {

    namespace {

        // of the faces' size: OCC 1766's spheres fail up to 5.6e-5 of their radius apart
        constexpr double nearBelow = 1e-4;
        constexpr int samples = 5;
        // the normals within 0.01 rad
        constexpr double parallel = 0.99995;

        struct PartFace {
            size_t part;
            TopoDS_Face face;
            Bnd_Box box;
            Handle(BRepAdaptor_Surface) surface;
        };

        bool IsAnalytic(GeomAbs_SurfaceType k) {
            return k == GeomAbs_Plane || k == GeomAbs_Cylinder || k == GeomAbs_Cone || k == GeomAbs_Sphere || k == GeomAbs_Torus;
        }

        // two planes, or a plane and another analytic surface, cannot run near one another over an area without meeting
        // it exactly or crossing it: OCC intersects them in closed form
        bool CanRunNear(GeomAbs_SurfaceType a, GeomAbs_SurfaceType b) {
            return !((a == GeomAbs_Plane && IsAnalytic(b)) || (b == GeomAbs_Plane && IsAnalytic(a)));
        }

        // the largest distance of a's samples that lie near b, where more than half of them do: farther than the faces'
        // tolerance (beyond it OCC no longer takes them as one surface), closer than nearBelow of their size, over b
        // and with the surfaces running nearly parallel there
        std::optional<double> GapToNear(const PartFace &pa, const PartFace &pb, double size) {
            const TopoDS_Face &a = pa.face, &b = pb.face;
            const std::vector<gp_Pnt2d> uv = PointsIn(a);
            if (uv.empty())
                return std::nullopt;
            const BRepAdaptor_Surface &sa = *pa.surface, &sb = *pb.surface;
            const Handle(Geom_Surface) onB = BRep_Tool::Surface(b);
            BRepTopAdaptor_FClass2d inB(b, Precision::PConfusion());
            const double low = 10.0 * (BRep_Tool::Tolerance(a) + BRep_Tool::Tolerance(b)), high = nearBelow * size;
            size_t near = 0;
            double gap = 0.0;
            for (const gp_Pnt2d &p : uv) {
                gp_Pnt pa, pb;
                gp_Vec du, dv, eu, ev;
                sa.D1(p.X(), p.Y(), pa, du, dv);
                GeomAPI_ProjectPointOnSurf onto(pa, onB);
                if (!onto.IsDone() || onto.NbPoints() == 0)
                    continue;
                const double d = onto.LowerDistance();
                if (d <= low || d >= high)
                    continue;
                double u, v;
                onto.LowerDistanceParameters(u, v);
                if (inB.Perform(gp_Pnt2d(u, v)) != TopAbs_IN)
                    continue;
                sb.D1(u, v, pb, eu, ev);
                const gp_Vec na = du.Crossed(dv), nb = eu.Crossed(ev);
                if (na.Magnitude() <= 0.0 || nb.Magnitude() <= 0.0 || std::abs(na.Normalized().Dot(nb.Normalized())) < parallel)
                    continue;
                ++near;
                gap = std::max(gap, d);
            }
            return 2 * near > uv.size() ? std::optional{gap} : std::nullopt;
        }

        double DiagonalOf(const Bnd_Box &box) { return std::sqrt(box.SquareExtent()); }

    }

    std::vector<gp_Pnt2d> PointsIn(const TopoDS_Face &f) {
        double u0, u1, v0, v1;
        BRepTools::UVBounds(f, u0, u1, v0, v1);
        BRepTopAdaptor_FClass2d inside(f, Precision::PConfusion());
        std::vector<gp_Pnt2d> out;
        for (int i = 0; i < samples; ++i)
            for (int j = 0; j < samples; ++j) {
                const gp_Pnt2d uv(u0 + (i + 0.5) / samples * (u1 - u0), v0 + (j + 0.5) / samples * (v1 - v0));
                if (inside.Perform(uv) == TopAbs_IN)
                    out.push_back(uv);
            }
        return out;
    }

    // OCC's surface intersection fails where two faces run almost on one another (it takes them as one surface, or
    // finds no section): OCC 1766, 1643
    std::optional<NearFaces> NearlyCoincidentFaces(const std::vector<TopoDS_Shape> &parts) {
        static Timer t("planex NearlyCoincidentFaces");
        Region reg(t);
        std::vector<PartFace> faces;
        double largest = 1.0;
        for (size_t i = 0; i < parts.size(); ++i)
            for (TopExp_Explorer f(parts[i], TopAbs_FACE); f.More(); f.Next()) {
                const TopoDS_Face &face = TopoDS::Face(f.Current());
                Bnd_Box box;
                BRepBndLib::Add(face, box);
                for (const gp_Pnt &c : {box.CornerMin(), box.CornerMax()})
                    largest = std::max({largest, std::abs(c.X()), std::abs(c.Y()), std::abs(c.Z())});
                faces.push_back({i, face, box, new BRepAdaptor_Surface(face, false)});
            }
        // the pre-split's: coordinates one rounding apart share a cell of it
        const double q = 1e-9 * largest;
        std::vector<size_t> byX(faces.size());
        for (size_t k = 0; k < faces.size(); ++k)
            byX[k] = k;
        std::ranges::sort(byX, [&](size_t a, size_t b) { return faces[a].box.CornerMin().X() < faces[b].box.CornerMin().X(); });
        for (size_t m = 0; m < byX.size(); ++m) {
            const PartFace &a = faces[byX[m]];
            for (size_t n = m + 1; n < byX.size() && faces[byX[n]].box.CornerMin().X() <= a.box.CornerMax().X(); ++n) {
                const PartFace &b = faces[byX[n]];
                if (a.part == b.part || a.box.IsOut(b.box) || !CanRunNear(a.surface->GetType(), b.surface->GetType()) ||
                    SurfaceMap(*a.surface, *b.surface, largest, q))
                    continue;
                const double size = std::max(DiagonalOf(a.box), DiagonalOf(b.box));
                if (const std::optional<double> gap = GapToNear(a, b, size))
                    return NearFaces{a.face, b.face, *gap};
                if (const std::optional<double> gap = GapToNear(b, a, size))
                    return NearFaces{b.face, a.face, *gap};
            }
        }
        return std::nullopt;
    }

}
