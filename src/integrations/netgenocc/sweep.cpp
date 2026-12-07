// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/sweep.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <BRepAdaptor_CompCurve.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepLib.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRepOffsetAPI_MakePipeShell.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <Geom_Plane.hxx>
#include <Law_Interpol.hxx>
#include <TColgp_Array1OfPnt2d.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <Precision.hxx>
#include <gp.hxx>
#include <gp_Ax1.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include "planex/integrations/netgenocc/compound.hpp"
#include "planex/integrations/netgenocc/featureorder.hpp"
#include "planex/integrations/netgenocc/prism.hpp"

namespace planex2d {

    namespace {

        gp_Dir NormalAt(const TopoDS_Shape &surface, const gp_Pnt &p) {
            double best = std::numeric_limits<double>::infinity();
            gp_Vec normal;
            for (TopExp_Explorer f(surface, TopAbs_FACE); f.More(); f.Next()) {
                const TopoDS_Face face = TopoDS::Face(f.Current());
                GeomAPI_ProjectPointOnSurf on(p, BRep_Tool::Surface(face));
                if (on.NbPoints() == 0 || on.LowerDistance() >= best)
                    continue;
                best = on.LowerDistance();
                double u, v;
                on.LowerDistanceParameters(u, v);
                gp_Pnt at;
                BRepGProp_Face(face).Normal(u, v, at, normal);
            }
            if (!(best < std::numeric_limits<double>::infinity()))
                throw std::invalid_argument("Sweep(surface=): the surface has no face");
            return gp_Dir(normal);
        }

        Handle(Law_Interpol) AngleLaw(const SweepCall &c) {
            Handle(Law_Interpol) law = new Law_Interpol();
            TColgp_Array1OfPnt2d values(1, (int)c.angles.size());
            for (size_t k = 0; k < c.angles.size(); ++k)
                values.SetValue((int)k + 1, c.angles[k]);
            law->Set(values);
            return law;
        }

        // OCC turns the sections relative to the first: the profile starts turned by the law's first angle about the
        // spine's tangent, right-handed
        gp_Trsf StartTurn(const SweepCall &c) {
            const BRepAdaptor_CompCurve spine(c.spine);
            gp_Pnt p;
            gp_Vec tangent;
            spine.D1(spine.FirstParameter(), p, tangent);
            gp_Trsf turn;
            turn.SetRotation(gp_Ax1(p, gp_Dir(tangent)), AngleLaw(c)->Value(0.0) * std::numbers::pi / 180.0);
            return turn;
        }

        // the angle law turns a helper curve about the spine, a tenth of its length away; OCC's sweep then keeps the
        // profile pointing at it as at an auxiliary spine
        TopoDS_Wire TurnedAuxiliary(const SweepCall &c) {
            const Handle(Law_Interpol) law = AngleLaw(c);
            const BRepAdaptor_CompCurve spine(c.spine);
            const double length = GCPnts_AbscissaPoint::Length(spine);
            constexpr int samples = 65;
            Handle(TColgp_HArray1OfPnt) points = new TColgp_HArray1OfPnt(1, samples);
            for (int k = 0; k < samples; ++k) {
                const double s = (double)k / (samples - 1);
                const GCPnts_AbscissaPoint at(spine, s * length, spine.FirstParameter());
                gp_Pnt p;
                gp_Vec tangent;
                spine.D1(at.Parameter(), p, tangent);
                const gp_Dir n = NormalAt(*c.surface, p);
                const gp_Dir side = gp_Dir(tangent).Crossed(n);
                const double a = law->Value(s) * std::numbers::pi / 180.0;
                points->SetValue(k + 1, p.Translated((gp_Vec(n) * std::cos(a) + gp_Vec(side) * std::sin(a)) * (0.1 * length)));
            }
            GeomAPI_Interpolate curve(points, false, 1e-9);
            curve.Perform();
            return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(curve.Curve()).Edge()).Wire();
        }

        // one angle all along keeps to the surface exactly: the profile starts turned (StartTurn) and the surface's normal
        // holds it; only a changing angle needs the approximated auxiliary spine
        bool IsSteadyTurn(const SweepCall &c) {
            for (const gp_Pnt2d &a : c.angles)
                if (a.Y() != c.angles.front().Y())
                    return false;
            return true;
        }

        void SetTrihedron(BRepOffsetAPI_MakePipeShell &pipe, const SweepCall &c) {
            if (c.guides.size() > 1)
                throw std::invalid_argument(c.call + "(guides=): a sweep follows one guide; for two or more, loft sections between them with "
                                                     "px3.MultiSections(sections, guides=)");
            // OCC's contact mode first moves the profile onto the guide, which fails for a polygon (a disc's seam vertex
            // lies on it); the profile already touches its guide, so the guide only turns it
            if (c.guides.size() == 1)
                pipe.SetMode(c.guides.front(), false, BRepFill_NoContact);
            else if (!c.angles.empty() && !IsSteadyTurn(c))
                pipe.SetMode(TurnedAuxiliary(c), true, BRepFill_NoContact);
            else if (c.surface) {
                if (!pipe.SetMode(*c.surface))
                    throw std::invalid_argument(c.call + "(surface=): the spine does not lie on the surface");
            } else if (c.direction)
                pipe.SetMode(*c.direction);
            else if (c.fixed)
                pipe.SetMode(gp_Ax2());
            else
                pipe.SetMode(false);
        }

        gp_Ax1 StartOf(const TopoDS_Wire &spine) {
            BRepAdaptor_CompCurve curve(spine);
            gp_Pnt p;
            gp_Vec t;
            curve.D1(curve.FirstParameter(), p, t);
            return {p, gp_Dir(t)};
        }

        // the plane turned the shortest way, about the line square to its normal and the spine's direction
        gp_Trsf OntoPath(const gp_Ax3 &plane, const TopoDS_Wire &spine) {
            const gp_Ax1 start = StartOf(spine);
            const gp_Vec axis = gp_Vec(plane.Direction()) ^ gp_Vec(start.Direction());
            gp_Dir x = plane.XDirection();
            if (axis.Magnitude() > Precision::Angular())
                x.Rotate(gp_Ax1(gp::Origin(), gp_Dir(axis)), plane.Direction().Angle(start.Direction()));
            gp_Trsf move;
            move.SetDisplacement(plane, gp_Ax3(start.Location(), start.Direction(), x));
            return move;
        }

        void CheckAcross(const TopoDS_Shape &base, const SweepCall &c) {
            BRepLib_FindSurface plane(base, Precision::Confusion(), true);
            if (!plane.Found())
                return;
            const gp_Dir n = Handle(Geom_Plane)::DownCast(plane.Surface())->Axis().Direction();
            if (std::abs(n.Dot(StartOf(c.spine).Direction())) < 1e-9)
                throw std::invalid_argument(c.call + "(profile): its plane holds the spine's direction at the spine's start, so the sweep "
                                                     "is flat; turn the profile square to the spine, or move_to_path=True");
        }

        TopoDS_Shape Swept(const TopoDS_Wire &profile, const SweepCall &c, bool solid, int first) {
            BRepOffsetAPI_MakePipeShell pipe(c.spine);
            SetTrihedron(pipe, c);
            pipe.SetTransitionMode(c.corners);
            pipe.SetTolerance(1e-7, 1e-7, 1e-7);
            pipe.SetMaxDegree(14);
            pipe.SetMaxSegments(200);
            TopoDS_Shape base = c.moveToPath ? profile.Moved(TopLoc_Location(OntoPath(*c.moveToPath, c.spine))) : TopoDS_Shape(profile);
            if (!c.angles.empty())
                base = base.Moved(TopLoc_Location(StartTurn(c)));
            if (solid)
                CheckAcross(base, c);
            pipe.Add(base, false, false);
            pipe.Build();
            if (!pipe.IsDone())
                throw std::invalid_argument(c.call + ": OCC cannot sweep the profile along the spine");
            if (solid && !pipe.MakeSolid())
                throw std::invalid_argument(c.call + ": OCC cannot close the sweep into a solid; is the profile closed?");
            MergeSweptProperties(pipe, base, profile);
            TagSwept(pipe, base, first);
            return pipe.Shape();
        }

        TopoDS_Solid SweptFace(const TopoDS_Face &face, const SweepCall &c) {
            const Profile profile{face, NetgenPropertiesOf(face)};
            const TopoDS_Wire outer = BRepTools::OuterWire(face);
            TopoDS_Shape solid = Swept(outer, c, true, 1);
            int first = EdgeCount(outer) + 1;
            for (TopExp_Explorer w(face, TopAbs_WIRE); w.More(); w.Next())
                if (!w.Current().IsSame(outer)) {
                    const TopoDS_Shape tool = Swept(TopoDS::Wire(w.Current()), c, true, first);
                    first += EdgeCount(w.Current());
                    BRepAlgoAPI_Cut hole(solid, tool);
                    if (!hole.IsDone() || hole.HasErrors())
                        throw std::runtime_error(c.call + ": OCC could not cut a hole of the profile out of the sweep");
                    PropagateProperties(hole, solid);
                    PropagateProperties(hole, tool);
                    solid = hole.Shape();
                }
            TopoDS_Solid out = OneSolid(solid, c.call);
            BRepLib::OrientClosedSolid(out);
            netgen::OCCGeometry::GetProperties(out) = SolidProperties(profile.props);
            return out;
        }

        std::vector<TopoDS_Solid> SweptSolids(const TopoDS_Shape &profile, const SweepCall &c) {
            std::vector<TopoDS_Solid> solids;
            for (TopExp_Explorer f(profile, TopAbs_FACE); f.More(); f.Next())
                solids.push_back(SweptFace(TopoDS::Face(f.Current()), c));
            if (solids.empty())
                throw std::invalid_argument(c.call + "(profile): the profile has no face; a profile is a Face, a Shape with faces or a "
                                                     "sketch with a closed region");
            return solids;
        }

    }

    TopoDS_Shape SweepSolid(const TopoDS_Shape &profile, const SweepCall &c) { return OneOrCompound(SweptSolids(profile, c)); }

    TopoDS_Shape SweptSurface(const TopoDS_Shape &wires, const SweepCall &c) {
        std::vector<TopoDS_Shape> surfaces;
        for (TopExp_Explorer w(wires, TopAbs_WIRE); w.More(); w.Next())
            surfaces.push_back(Swept(TopoDS::Wire(w.Current()), c, false, 1));
        if (surfaces.empty())
            throw std::invalid_argument(c.call + "(profile): the profile has no wire to sweep");
        return OneOrCompound(surfaces);
    }

    TopoDS_Shape SweptCutSolid(const TopoDS_Shape &target, const TopoDS_Shape &profile, const SweepCall &c, const std::string &scope) {
        if (!TopExp_Explorer(target, TopAbs_SOLID).More())
            throw std::invalid_argument("SweptCut(target): the target has no solid; a SweptCut subtracts from a solid");
        return CutFrom(target, SweptSolids(profile, c),
                       {"SweptCut: OCC could not cut the sweep from the target",
                        "SweptCut(profile): the sweep removes the whole target; use a smaller profile",
                        "SweptCut(profile): the sweep removes nothing from the target; check the profile's place and the spine"},
                       scope);
    }

}
