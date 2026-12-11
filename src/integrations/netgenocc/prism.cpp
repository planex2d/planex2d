// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/prism.hpp"

#include <algorithm>
#include <limits>
#include <numbers>

#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepOffsetAPI_DraftAngle.hxx>

#include "planex/core/config.hpp"
#include "planex/integrations/netgenocc/featureorder.hpp"
#include "planex/integrations/netgenocc/pairfilter.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"

namespace planex2d {

    void PrismCall::Check() const {
        if (length && until.IsGiven())
            throw std::invalid_argument(call + ": give a length or until=, not both");
        const double first = length.value_or(0.0);
        if (!std::isfinite(first) || !std::isfinite(length2) || first < 0.0 || length2 < 0.0)
            throw std::invalid_argument(call + "(length, length2): lengths are finite and not negative, got " + std::to_string(first) +
                                        " and " + std::to_string(length2));
        if (!until.IsGiven() && first + length2 <= 0.0)
            throw std::invalid_argument(call + ": give a length or until=, e.g. " + call + "(..., 3)");
        if (!std::isfinite(offset))
            throw std::invalid_argument(call + "(offset=): the offset is finite, got " + std::to_string(offset));
        if (offset != 0.0 && !until.IsGiven())
            throw std::invalid_argument(call + "(offset=): offset= moves the end given by until=; with a length, give the "
                                               "length it adds up to");
        if (draft != 0.0 && std::abs(dir.Dot(normal)) < 1.0 - 1e-12)
            throw std::invalid_argument(call + "(draft=): a draft needs dir along the profile's normal; leave dir= out or give the "
                                               "normal");
        if (!(std::abs(draft) < std::numbers::pi / 2.0))
            throw std::invalid_argument(call + "(draft=): the draft is in (-90, 90) degrees");
        if (target.IsNull() && until.reach != Until::No)
            throw std::invalid_argument(call + "(until=px." + (until.reach == Until::First ? "first" : "last") +
                                        "): a Pad has no target to reach; until= is a px.Plane, a flat face or a planex object "
                                        "(px.Pocket takes px.first and px.last)");
    }

    // the direction of a prism: the normal (a Pocket: against it) unless dir is given, turned around by reverse
    gp_Dir PrismDirection(const Vector3 &normal, const std::optional<Vector3> &dir, bool reverse, bool pocket, const std::string &call) {
        const gp_Vec n(ToOCC(normal));
        const gp_Vec v = dir ? gp_Vec(ToOCC(*dir)) : n.Multiplied(pocket ? -1.0 : 1.0);
        if (v.Magnitude() <= Precision::Confusion())
            throw std::invalid_argument(call + "(dir): the direction is zero; give a direction that leaves the profile's plane, "
                                               "e.g. dir=(0, 0, 1)");
        gp_Dir d(v);
        if (reverse)
            d.Reverse();
        if (std::abs(d.Dot(gp_Dir(n))) <= 1e-9)
            throw std::invalid_argument(call + "(dir): the direction runs parallel to the profile's plane; give one that leaves it, "
                                               "e.g. dir=(0, 0, 1)");
        return d;
    }

    void MergeSweptProperties(BRepBuilderAPI_MakeShape &sweep, const TopoDS_Shape &base, const TopoDS_Shape &profile) {
        TopTools_IndexedMapOfShape edges, vertices, profileEdges, profileVertices;
        TopExp::MapShapes(base, TopAbs_EDGE, edges);
        TopExp::MapShapes(base, TopAbs_VERTEX, vertices);
        TopExp::MapShapes(profile, TopAbs_EDGE, profileEdges);
        TopExp::MapShapes(profile, TopAbs_VERTEX, profileVertices);
        for (int k = 1; k <= edges.Extent(); ++k)
            MergeGenerated(sweep, edges(k), profileEdges(k));
        for (int k = 1; k <= vertices.Extent(); ++k)
            MergeGenerated(sweep, vertices(k), profileVertices(k));
    }

    // the caps copied, not the profile at a location: OCC's STEP writer drops some caps' locations (one moved by
    // (-0, -0, -0), a circle's far cap) from its record, and netgen's then finds no entity to write their names on
    TopoDS_Solid Swept(const Profile &profile, const gp_Vec &back, const gp_Vec &along) {
        gp_Trsf shift;
        shift.SetTranslation(back.Reversed());
        const TopoDS_Shape base = profile.face.Moved(TopLoc_Location(shift));
        BRepPrimAPI_MakePrism prism(base, along.Added(back), true);
        MergeSweptProperties(prism, base, profile.face);
        TagSwept(prism, base);
        netgen::OCCGeometry::GetProperties(prism.FirstShape()) = CapProperties(profile.props);
        netgen::OCCGeometry::GetProperties(prism.LastShape()) = CapProperties(profile.props);
        TopoDS_Solid solid = TopoDS::Solid(prism.Shape());
        BRepLib::OrientClosedSolid(solid);
        return solid;
    }

    namespace {

        // each side is drafted alone about the profile's plane, so both narrow away from it; the caps are the faces parallel
        // to the plane
        TopoDS_Solid DraftedSide(const Profile &profile, const gp_Vec &along, double angle, const std::string &call) {
            const TopoDS_Solid prism = Swept(profile, gp_Vec(0.0, 0.0, 0.0), along);
            const gp_Pln neutral = BRepAdaptor_Surface(profile.face).Plane();
            BRepOffsetAPI_DraftAngle draft(prism);
            for (TopExp_Explorer f(prism, TopAbs_FACE); f.More(); f.Next()) {
                const BRepAdaptor_Surface s(TopoDS::Face(f.Current()));
                if (s.GetType() == GeomAbs_Plane && std::abs(s.Plane().Axis().Direction().Dot(neutral.Axis().Direction())) > 0.5)
                    continue;
                draft.Add(TopoDS::Face(f.Current()), gp_Dir(along), angle, neutral);
                if (!draft.AddDone())
                    throw std::invalid_argument(call + "(draft=): OCC cannot draft a side face of the prism; try a smaller angle");
            }
            draft.Build();
            if (!draft.IsDone())
                throw std::runtime_error(call + "(draft=): OCC could not draft the prism's side faces");
            PropagateProperties(draft, prism);
            PropagateToModifiedFaces(draft, prism);
            return OneSolid(draft.Shape(), call);
        }

        double Lowest(const TopoDS_Shape &s, const gp_Dir &dir) {
            double low = std::numeric_limits<double>::infinity();
            for (TopExp_Explorer v(s, TopAbs_VERTEX); v.More(); v.Next())
                low = std::min(low, gp_Vec(BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).XYZ()).Dot(gp_Vec(dir)));
            return low;
        }

        double Highest(const TopoDS_Shape &s, const gp_Dir &dir) { return -Lowest(s, dir.Reversed()); }

    }

    TopoDS_Solid Extruded(const Profile &profile, const PrismCall &c, double back, double along) {
        if (c.draft == 0.0)
            return Swept(profile, c.Along(back), c.Along(along));
        if (back <= 0.0)
            return DraftedSide(profile, c.Along(along), c.draft, c.call);
        if (along <= 0.0) {
            const TopoDS_Solid behind = DraftedSide(profile, c.Along(-back), c.draft, c.call);
            SwapCapTags(behind);
            return behind;
        }
        const TopoDS_Solid ahead = DraftedSide(profile, c.Along(along), c.draft, c.call), behind = DraftedSide(profile, c.Along(-back), c.draft, c.call);
        SwapCapTags(behind);
        BRepAlgoAPI_Fuse both(ahead, behind);
        if (!both.IsDone() || both.HasErrors())
            throw std::runtime_error(c.call + "(draft=): OCC could not join the two drafted sides");
        PropagateProperties(both, ahead);
        PropagateProperties(both, behind);
        return OneSolid(both.Shape(), c.call);
    }

    // the prism split by the face: the piece at the profile's start is kept, so the prism ends where it first crosses the face,
    // or with last every piece but the one at the far end, so it ends where it crosses the face the last time
    TopoDS_Solid EndedAtFace(const TopoDS_Face &end, const Profile &profile, const PrismCall &c, bool last) {
        if (c.offset != 0.0)
            throw std::invalid_argument(c.call + "(until=, offset=): offset= with a curved face is not available yet");
        Bnd_Box all = OCCBox(profile.face);
        all.Add(OCCBox(end));
        const double size = all.CornerMin().Distance(all.CornerMax());
        const TopoDS_Solid prism = Extruded(profile, c, c.length2, 2.0 * size / std::abs(c.dir.Dot(c.normal)));
        TopTools_ListOfShape arguments, tools;
        arguments.Append(prism);
        tools.Append(CopiedForOCC(end));
        BRepAlgoAPI_Splitter split;
        split.SetArguments(arguments);
        split.SetTools(tools);
        split.Build();
        if (!split.IsDone() || split.HasErrors())
            throw std::runtime_error(c.call + "(until=): OCC could not cut the prism at the face");
        PropagateProperties(split, prism);
        const double start = Lowest(prism, c.dir), far = Highest(prism, c.dir), tol = 1e-9 * std::max(1.0, size);
        std::vector<TopoDS_Solid> pieces, kept;
        for (TopExp_Explorer s(split.Shape(), TopAbs_SOLID); s.More(); s.Next()) {
            pieces.push_back(TopoDS::Solid(s.Current()));
            if (last ? Highest(s.Current(), c.dir) < far - tol : Lowest(s.Current(), c.dir) <= start + tol)
                kept.push_back(pieces.back());
        }
        if (pieces.size() < 2 || kept.empty() || (!last && kept.size() != 1))
            throw std::invalid_argument(c.call + "(until=): the face does not cut across the whole prism; give a face the profile's path "
                                                 "crosses everywhere");
        TopTools_IndexedMapOfShape caps;
        for (const TopoDS_Shape &piece : split.Modified(end))
            caps.Add(piece);
        caps.Add(end);
        for (const TopoDS_Solid &piece : kept)
            for (TopExp_Explorer f(piece, TopAbs_FACE); f.More(); f.Next())
                if (caps.Contains(f.Current()))
                    netgen::OCCGeometry::GetProperties(f.Current()) = CapProperties(profile.props);
        if (kept.size() == 1)
            return kept.front();
        TopTools_ListOfShape first, rest;
        first.Append(kept.front());
        for (size_t k = 1; k < kept.size(); ++k)
            rest.Append(kept[k]);
        BRepAlgoAPI_Fuse joined;
        joined.SetArguments(first);
        joined.SetTools(rest);
        joined.Build();
        if (!joined.IsDone() || joined.HasErrors())
            throw std::runtime_error(c.call + "(until=): OCC could not join the prism's pieces up to the face");
        for (const TopoDS_Solid &piece : kept)
            PropagateProperties(joined, piece);
        return OneSolid(joined.Shape(), c.call);
    }

    FarSide BeyondPlane(const TopoDS_Shape &prism, const gp_Pln &plane, const gp_Dir &beyond) {
        const Bnd_Box reach = OCCBox(prism);
        const double size = 4.0 * reach.CornerMin().Distance(reach.CornerMax());
        const gp_Pnt middle(reach.CornerMin().XYZ().Added(reach.CornerMax().XYZ()).Multiplied(0.5));
        const gp_Dir n = plane.Axis().Direction();
        const gp_Pnt onPlane = middle.Translated(gp_Vec(n).Multiplied(gp_Vec(middle, plane.Location()).Dot(gp_Vec(n))));
        const gp_Ax2 axes(onPlane, beyond);
        const gp_Vec corner = gp_Vec(axes.XDirection()).Added(gp_Vec(axes.YDirection())).Multiplied(-0.5 * size);
        // BottomFace is the box's face at z = 0, the plane
        BRepPrimAPI_MakeBox box(gp_Ax2(onPlane.Translated(corner), beyond, axes.XDirection()), size, size, size);
        return {box.Shape(), box.BottomFace()};
    }

    TopoDS_Solid CutAtPlane(const TopoDS_Solid &prism, const gp_Pln &plane, const Profile &profile, const PrismCall &c) {
        const gp_Dir n = plane.Axis().Direction();
        const FarSide farSide = BeyondPlane(prism, plane, c.dir.Dot(n) > 0.0 ? n : n.Reversed());
        BRepAlgoAPI_Cut cut(prism, farSide.box);
        if (!cut.IsDone() || cut.HasErrors())
            throw std::runtime_error(c.call + "(until=): OCC could not cut the prism at the plane");
        PropagateProperties(cut, prism);
        const TopTools_ListOfShape &end = cut.Modified(farSide.bottom);
        if (end.IsEmpty())
            throw std::runtime_error(c.call + "(until=): OCC gave no end face at the plane");
        for (const TopoDS_Shape &s : end)
            netgen::OCCGeometry::GetProperties(s) = CapProperties(profile.props);
        return OneSolid(cut.Shape(), c.call);
    }

    double TravelTo(const gp_Pln &plane, const Profile &profile, const PrismCall &c) {
        const gp_Dir n = plane.Axis().Direction();
        const double slope = c.dir.Dot(n);
        if (std::abs(slope) <= 1e-9)
            throw std::invalid_argument(c.call + "(until=): dir runs parallel to the plane, which it never reaches; give a dir that crosses it");
        const Bnd_Box box = OCCBox(profile.face);
        const gp_Pnt lo = box.CornerMin(), hi = box.CornerMax();
        double nearest = std::numeric_limits<double>::infinity(), farthest = -nearest;
        for (int corner = 0; corner < 8; ++corner) {
            const gp_Pnt p((corner & 1) ? hi.X() : lo.X(), (corner & 2) ? hi.Y() : lo.Y(), (corner & 4) ? hi.Z() : lo.Z());
            const double t = gp_Vec(p, plane.Location()).Dot(gp_Vec(n)) / slope;
            nearest = std::min(nearest, t);
            farthest = std::max(farthest, t);
        }
        if (nearest <= Precision::Confusion())
            throw std::invalid_argument(c.call + "(until=): the plane does not lie ahead of the whole profile along dir (it meets the "
                                                 "profile's bounding box); move the plane or turn dir around with reverse=True");
        return farthest;
    }

    // a face along dir (a side wall, a bore) is no end, the prism runs past it: its normal at the point nearest p is square
    // to dir
    bool RunsAlong(const TopoDS_Face &face, const gp_Pnt &p, const gp_Dir &dir) {
        GeomAPI_ProjectPointOnSurf nearest(p, BRep_Tool::Surface(face));
        if (nearest.NbPoints() == 0)
            return false;
        double u, v;
        nearest.LowerDistanceParameters(u, v);
        gp_Pnt at;
        gp_Vec du, dv;
        BRepAdaptor_Surface(face).D1(u, v, at, du, dv);
        const gp_Vec n = du.Crossed(dv);
        return n.Magnitude() > 0.0 && std::abs(n.Normalized().Dot(gp_Vec(dir))) <= 1e-9;
    }

    int ReachedFace(const TopoDS_Solid &prism, const Profile &profile, const PrismCall &c, TopTools_IndexedMapOfShape &faces) {
        TopExp::MapShapes(CopiedForOCC(c.target), TopAbs_FACE, faces);
        GProp_GProps from;
        BRepGProp::SurfaceProperties(profile.face, from);
        const double sign = c.dir.Dot(c.normal) > 0.0 ? 1.0 : -1.0;
        const bool first = c.until.reach == Until::First;
        int found = 0;
        double best = 0.0;
        for (int k = 1; k <= faces.Extent(); ++k) {
            TopTools_ListOfShape face, tool;
            face.Append(faces(k));
            tool.Append(prism);
            BRepAlgoAPI_Common piece;
            piece.SetArguments(face);
            piece.SetTools(tool);
            piece.Build();
            GProp_GProps props;
            BRepGProp::SurfaceProperties(piece.Shape(), props);
            if (props.Mass() <= 1e-9 * from.Mass() || RunsAlong(TopoDS::Face(faces(k)), props.CentreOfMass(), c.dir))
                continue;
            const double height = sign * gp_Vec(from.CentreOfMass(), props.CentreOfMass()).Dot(gp_Vec(c.normal));
            if (height <= Precision::Confusion() || (found && (first ? height >= best : height <= best)))
                continue;
            found = k;
            best = height;
        }
        if (!found)
            throw std::invalid_argument(c.call + "(until=px." + (first ? "first" : "last") + "): the prism meets no face of the target "
                                                 "ahead of the profile; check dir and the profile's place");
        return found;
    }

    // the prism up to the plane moved by c.offset along its normal, away from the profile if positive
    TopoDS_Solid EndedAt(const gp_Pln &plane, const Profile &profile, const PrismCall &c) {
        gp_Dir beyond = plane.Axis().Direction();
        if (c.dir.Dot(beyond) < 0.0)
            beyond.Reverse();
        const gp_Pln end = plane.Translated(gp_Vec(beyond).Multiplied(c.offset));
        double travel;
        try {
            travel = TravelTo(end, profile, c);
        } catch (const std::invalid_argument &) {
            if (c.offset == 0.0)
                throw;
            throw std::invalid_argument(c.call + "(until=, offset=" + std::to_string(c.offset) + "): the end offset from the "
                                                 "plane does not lie ahead of the whole profile along dir; give a smaller offset");
        }
        const TopoDS_Solid prism = Extruded(profile, c, c.length2, 2.0 * travel);
        return CutAtPlane(prism, end, profile, c);
    }

    TopoDS_Solid EndedAtReachedFace(const Profile &profile, const PrismCall &c) {
        const TopoDS_Solid prism = Swept(profile, c.Along(c.length2), c.Along(ReachLength(profile, c)));
        TopTools_IndexedMapOfShape faces;
        const int k = ReachedFace(prism, profile, c, faces);
        const TopoDS_Face hit = TopoDS::Face(faces(k));
        const BRepAdaptor_Surface surface(hit);
        if (surface.GetType() != GeomAbs_Plane)
            return EndedAtFace(hit, profile, c, c.until.reach == Until::Last);
        const gp_Pln plane = surface.Plane();
        TravelTo(plane, profile, c);
        return EndedAt(plane, profile, c);
    }

    TopoDS_Solid PrismOf(const TopoDS_Face &face, const PrismCall &c) {
        const Profile profile{face, NetgenPropertiesOf(face)};
        TopoDS_Solid solid;
        if (c.until.plane)
            solid = EndedAtPlane(profile, c);
        else if (c.until.face)
            solid = EndedAtFace(*c.until.face, profile, c);
        else if (c.until.reach != Until::No)
            solid = EndedAtReachedFace(profile, c);
        else
            solid = Extruded(profile, c, c.length2, c.length.value_or(0.0));
        netgen::OCCGeometry::GetProperties(solid) = SolidProperties(profile.props);
        return solid;
    }

    TopoDS_Shape CutFrom(const TopoDS_Shape &given, const std::vector<TopoDS_Solid> &cutters, const CutMessages &messages,
                         const std::string &scope) {
        NumberFaces(cutters, scope);
        const TopoDS_Shape result = WithPreSplitOrWhole([&](bool split) {
            const TopoDS_Shape target = CopiedForOCC(given);
            TopTools_ListOfShape from, tools;
            from.Append(target);
            for (const TopoDS_Solid &s : cutters)
                tools.Append(s);
            const PreSplitParts preSplit = split ? PreSplitTogether(from, tools) : PreSplitParts();
            const OCCOperation<BRepAlgoAPI_Cut> made = OCCOperation<BRepAlgoAPI_Cut>::Of(from, tools, preSplit.planeOf, false);
            BRepAlgoAPI_Cut &cut = *made.op;
            cut.SetArguments(from);
            cut.SetTools(tools);
            cut.Build();
            if (!cut.IsDone() || cut.HasErrors())
                throw std::runtime_error(messages.failed);
            ThroughPreSplit<BRepAlgoAPI_Cut> history(preSplit.images, cut);
            PropagateProperties(history, target);
            for (TopExp_Explorer s(target, TopAbs_SOLID); s.More(); s.Next())
                for (const TopoDS_Shape &m : history.Modified(s.Current()))
                    MergeProperties(s.Current(), m);
            for (const TopoDS_Solid &s : cutters)
                PropagateProperties(history, s);
            return cut.Shape();
        });
        std::vector<TopoDS_Solid> solids;
        for (TopExp_Explorer s(result, TopAbs_SOLID); s.More(); s.Next())
            solids.push_back(TopoDS::Solid(s.Current()));
        if (solids.empty())
            throw std::invalid_argument(messages.removesAll);
        if (std::abs(VolumeOf(result) - VolumeOf(given)) <= 1e-9 * VolumeOf(given))
            throw std::invalid_argument(messages.removesNothing);
        return OneOrCompound(solids);
    }

    TopoDS_Shape PocketSolid(const TopoDS_Shape &profile, const PrismCall &c, const std::string &scope) {
        c.Check();
        if (!TopExp_Explorer(c.target, TopAbs_SOLID).More())
            throw std::invalid_argument(c.call + "(target): the target has no solid; a Pocket subtracts from a solid");
        return CutFrom(c.target, PrismsOf(profile, c),
                       {c.call + ": OCC could not cut the prism from the target",
                        c.call + "(profile): the prism removes the whole target; use a smaller profile or length",
                        c.call + "(profile): the prism removes nothing from the target; check the profile's place, dir and reverse"},
                       scope);
    }

}
