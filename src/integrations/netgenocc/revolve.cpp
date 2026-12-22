// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/revolve.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <BRepAdaptor_Curve.hxx>
#include <BRepLib.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <Geom_Plane.hxx>
#include <Precision.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pln.hxx>
#include <gp_Trsf.hxx>

#include "planex/integrations/netgenocc/compound.hpp"
#include "planex/integrations/netgenocc/featureorder.hpp"
#include "planex/integrations/netgenocc/prism.hpp"

namespace planex2d {

    namespace {

        // a profile point turns along the profile's plane where (r - p).(n x a) = 0: a profile on both sides of that line
        // (the axis itself where the axis lies in the plane) would give a solid that cuts through itself, and an axis along
        // the plane's normal turns the whole profile within its plane; a profile with no plane of its own (a straight wire)
        // is not checked
        void CheckBesideAxis(const TopoDS_Shape &profile, const gp_Ax1 &axis, const std::string &call) {
            BRepLib_FindSurface found(profile, Precision::Confusion(), true);
            if (!found.Found())
                return;
            const gp_Pln plane = Handle(Geom_Plane)::DownCast(found.Surface())->Pln();
            const gp_Dir n = plane.Axis().Direction();
            const gp_Vec turning = gp_Vec(n).Crossed(gp_Vec(axis.Direction()));
            // px3's 1e-9 on the cosine, as for an axis in the plane
            if (turning.Magnitude() <= 1e-9)
                throw std::invalid_argument(call + "(axis): the axis runs along the profile's normal, so the profile would turn within its own "
                                                   "plane; give an axis in the profile's plane or beside it");
            const bool isInPlane = std::abs(n.Dot(axis.Direction())) <= 1e-9 && plane.Distance(axis.Location()) <= Precision::Confusion();
            const gp_Vec side = turning.Normalized();
            double lo = std::numeric_limits<double>::infinity(), hi = -lo;
            for (TopExp_Explorer e(profile, TopAbs_EDGE); e.More(); e.Next()) {
                const BRepAdaptor_Curve c(TopoDS::Edge(e.Current()));
                for (int k = 0; k <= 16; ++k) {
                    const double s = gp_Vec(axis.Location(), c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 16.0)).Dot(side);
                    lo = std::min(lo, s);
                    hi = std::max(hi, s);
                }
            }
            const double tol = 1e-9 * std::max(1.0, hi - lo);
            if (lo < -tol && hi > tol)
                throw std::invalid_argument(isInPlane ? call + "(axis): the profile lies on both sides of the axis, so the solid would cut through "
                                                               "itself; give an axis along the profile's edge or beside it"
                                                      : call + "(axis): the profile lies on both sides of the line where it would turn along its own "
                                                               "plane, so the solid would cut through itself; give an axis beside the profile");
        }

        TopoDS_Solid Revolved(const TopoDS_Face &face, const gp_Ax1 &axis, double angle, double angle2, const std::string &call) {
            CheckBesideAxis(face, axis, call);
            const Profile profile{face, NetgenPropertiesOf(face)};
            gp_Trsf back;
            back.SetRotation(axis, -angle2);
            const TopoDS_Shape base = face.Moved(TopLoc_Location(back));
            BRepPrimAPI_MakeRevol revol(base, axis, angle + angle2);
            MergeSweptProperties(revol, base, face);
            TagSwept(revol, base);
            if (angle + angle2 < 2.0 * std::numbers::pi) {
                netgen::OCCGeometry::GetProperties(revol.FirstShape()) = CapProperties(profile.props);
                netgen::OCCGeometry::GetProperties(revol.LastShape()) = CapProperties(profile.props);
            }
            TopoDS_Solid solid = OneSolid(revol.Shape(), call);
            BRepLib::OrientClosedSolid(solid);
            netgen::OCCGeometry::GetProperties(solid) = SolidProperties(profile.props);
            return solid;
        }

    }

    std::vector<TopoDS_Solid> RevolvedSolids(const TopoDS_Shape &profile, const gp_Ax1 &axis, double angle, double angle2, const char *call) {
        std::vector<TopoDS_Solid> solids;
        for (TopExp_Explorer f(profile, TopAbs_FACE); f.More(); f.Next())
            solids.push_back(Revolved(TopoDS::Face(f.Current()), axis, angle, angle2, call));
        if (solids.empty())
            throw std::invalid_argument(std::string(call) + "(profile): the profile has no face; a profile is a Face, a Shape with faces or a "
                                                            "sketch with a closed region");
        return solids;
    }

    TopoDS_Shape RevolvedSurface(const TopoDS_Shape &wires, const gp_Ax1 &axis, double angle, double angle2) {
        std::vector<TopoDS_Shape> surfaces;
        for (TopExp_Explorer w(wires, TopAbs_WIRE); w.More(); w.Next()) {
            CheckBesideAxis(w.Current(), axis, "Revolve");
            gp_Trsf back;
            back.SetRotation(axis, -angle2);
            const TopoDS_Shape base = w.Current().Moved(TopLoc_Location(back));
            BRepPrimAPI_MakeRevol revol(base, axis, angle + angle2);
            MergeSweptProperties(revol, base, w.Current());
            TagSwept(revol, base);
            surfaces.push_back(revol.Shape());
        }
        if (surfaces.empty())
            throw std::invalid_argument("Revolve(profile): the profile has no wire to turn");
        return OneOrCompound(surfaces);
    }

    TopoDS_Shape RevolveSolid(const TopoDS_Shape &profile, const gp_Ax1 &axis, double angle, double angle2) {
        return OneOrCompound(RevolvedSolids(profile, axis, angle, angle2, "Revolve"));
    }

    TopoDS_Shape RevolvedCutSolid(const TopoDS_Shape &target, const TopoDS_Shape &profile, const gp_Ax1 &axis, double angle, double angle2,
                                  const std::string &scope) {
        if (!TopExp_Explorer(target, TopAbs_SOLID).More())
            throw std::invalid_argument("RevolvedCut(target): the target has no solid; a RevolvedCut subtracts from a solid");
        return CutFrom(target, RevolvedSolids(profile, axis, angle, angle2, "RevolvedCut"),
                       {"RevolvedCut: OCC could not cut the revolved profile from the target",
                        "RevolvedCut(profile): the revolved profile removes the whole target; use a smaller profile or angle",
                        "RevolvedCut(profile): the revolved profile removes nothing from the target; check the profile's place and the axis"},
                       scope);
    }

}
