// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/hole.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <IntCurvesFace_ShapeIntersector.hxx>
#include <gp_Ax3.hxx>
#include <gp_Lin.hxx>

#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/featureorder.hpp"

namespace planex2d {

    namespace {

        std::string Which(size_t k) { return "hole " + std::to_string(k + 1); }

        std::vector<double> Ahead(const TopoDS_Shape &shape, const gp_Lin &axis) {
            IntCurvesFace_ShapeIntersector hits;
            hits.Load(shape, Precision::Confusion());
            hits.Perform(axis, Precision::Confusion(), Precision::Infinite());
            std::vector<double> out;
            for (int i = 1; i <= hits.NbPnt(); ++i)
                if (hits.WParameter(i) > Precision::Confusion())
                    out.push_back(hits.WParameter(i));
            std::sort(out.begin(), out.end());
            return out;
        }

        double Through(const TopoDS_Shape &target, const gp_Lin &axis) {
            const Bnd_Box box = OCCBox(target);
            const gp_Pnt lo = box.CornerMin(), hi = box.CornerMax();
            double reach = 0.0;
            for (int corner = 0; corner < 8; ++corner) {
                const gp_Pnt p((corner & 1) ? hi.X() : lo.X(), (corner & 2) ? hi.Y() : lo.Y(), (corner & 4) ? hi.Z() : lo.Z());
                reach = std::max(reach, gp_Vec(axis.Location(), p).Dot(gp_Vec(axis.Direction())));
            }
            return reach + 1e-3 * lo.Distance(hi);
        }

        double DepthToPlane(const gp_Pln &plane, const gp_Lin &axis, double offset, size_t k) {
            gp_Dir n = plane.Axis().Direction();
            if (n.Dot(axis.Direction()) < 0.0)
                n.Reverse();
            const double slope = n.Dot(axis.Direction());
            if (slope <= 1e-9)
                throw std::invalid_argument("Hole(until=): the axis of " + Which(k) + " runs along the plane, which it never reaches");
            const double t = (gp_Vec(axis.Location(), plane.Location()).Dot(gp_Vec(n)) + offset) / slope;
            if (t <= Precision::Confusion())
                throw std::invalid_argument("Hole(until=): the end does not lie ahead of " + Which(k) + " along dir; move it or turn dir "
                                            "around with reverse=True");
            return t;
        }

        double Depth(const TopoDS_Shape &target, const gp_Lin &axis, const HoleCall &c, size_t k) {
            if (c.length)
                return *c.length;
            if (c.until.plane)
                return DepthToPlane(*c.until.plane, axis, c.offset, k);
            if (c.until.face) {
                const std::vector<double> hits = Ahead(*c.until.face, axis);
                if (hits.empty())
                    throw std::invalid_argument("Hole(until=): the axis of " + Which(k) + " misses the face ahead");
                return hits.front();
            }
            if (c.until.reach != Until::No) {
                const std::vector<double> hits = Ahead(target, axis);
                if (hits.empty())
                    throw std::invalid_argument(std::string("Hole(until=px.") + (c.until.reach == Until::First ? "first" : "last") +
                                                "): the axis of " + Which(k) + " meets no face of the target ahead");
                const double t = (c.until.reach == Until::First ? hits.front() : hits.back()) + c.offset;
                if (t <= Precision::Confusion())
                    throw std::invalid_argument("Hole(until=, offset=): the offset puts the end of " + Which(k) + " behind its start");
                return t;
            }
            return Through(target, axis);
        }

        // the hole's outline in the plane of its axis, x the radius and z the depth, from the start on the axis
        std::vector<gp_Pnt> Outline(double r, double depth, bool through, const HoleCall &c, size_t k) {
            std::vector<gp_Pnt> out{gp_Pnt(0.0, 0.0, 0.0)};
            if (c.counterbore) {
                const Counterbore &cb = *c.counterbore;
                if (!(cb.d / 2.0 > r) || !(cb.depth < depth))
                    throw std::invalid_argument("Hole(counterbore=): the counterbore of " + Which(k) + " (d = " + NumberText(cb.d) +
                                                ", depth = " + NumberText(cb.depth) + ") is not wider than the hole or not shallower");
                out.insert(out.end(), {gp_Pnt(cb.d / 2.0, 0.0, 0.0), gp_Pnt(cb.d / 2.0, 0.0, cb.depth), gp_Pnt(r, 0.0, cb.depth)});
            } else if (c.countersink) {
                const Countersink &cs = *c.countersink;
                const double sink = (cs.d / 2.0 - r) / std::tan(cs.angle / 2.0);
                if (!(cs.d / 2.0 > r) || !(sink < depth))
                    throw std::invalid_argument("Hole(countersink=): the countersink of " + Which(k) + " (d = " + NumberText(cs.d) +
                                                ") is not wider than the hole or reaches past its end");
                out.insert(out.end(), {gp_Pnt(cs.d / 2.0, 0.0, 0.0), gp_Pnt(r, 0.0, sink)});
            } else {
                out.emplace_back(r, 0.0, 0.0);
            }
            out.emplace_back(r, 0.0, depth);
            out.emplace_back(0.0, 0.0, c.pointAngle && !through ? depth + r / std::tan(*c.pointAngle / 2.0) : depth);
            return out;
        }

        TopoDS_Solid Tool(const HoleAt &h, double depth, bool through, const HoleCall &c, size_t k) {
            BRepBuilderAPI_MakePolygon polygon;
            for (const gp_Pnt &p : Outline(h.d / 2.0, depth, through, c, k))
                polygon.Add(p);
            polygon.Close();
            const TopoDS_Face face = BRepBuilderAPI_MakeFace(polygon.Wire(), true).Face();
            BRepPrimAPI_MakeRevol revol(face, gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)), 2.0 * std::numbers::pi);
            TagSwept(revol, face);
            const TopoDS_Solid tool = OneSolid(revol.Shape(), "Hole");
            gp_Trsf place;
            place.SetDisplacement(gp_Ax3(), gp_Ax3(h.center, c.dir));
            BRepBuilderAPI_Transform moved(tool, place, true);
            PropagateProperties(moved, tool);
            return TopoDS::Solid(moved.Shape());
        }

    }

    TopoDS_Shape HoleSolid(const TopoDS_Shape &target, const std::vector<HoleAt> &holes, const HoleCall &c, const std::string &scope) {
        if (!TopExp_Explorer(target, TopAbs_SOLID).More())
            throw std::invalid_argument("Hole(target): the target has no solid; a Hole subtracts from a solid");
        if (c.offset != 0.0 && c.until.face)
            throw std::invalid_argument("Hole(until=, offset=): offset= with a curved face is not available yet");
        const bool through = !c.length && !c.until.IsGiven();
        std::vector<TopoDS_Solid> tools;
        for (size_t k = 0; k < holes.size(); ++k) {
            const gp_Lin axis(holes[k].center, c.dir);
            tools.push_back(Tool(holes[k], Depth(target, axis, c, k), through, c, k));
        }
        return CutFrom(target, tools,
                       {"Hole: OCC could not cut the holes from the target",
                        "Hole(sketch): the holes remove the whole target; give smaller holes",
                        "Hole(sketch): the holes remove nothing from the target; check the sketch's place, dir and reverse"},
                       scope);
    }

}
