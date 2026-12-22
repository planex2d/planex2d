// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/pairfilter.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include <BOPDS_DS.hxx>
#include <BOPDS_Iterator.hxx>
#include <BOPDS_Tools.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <Precision.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pln.hxx>

namespace planex2d {

    namespace {

        // ten times OCC's Precision::Confusion(): its boxes are grown by the shapes' tolerance (most 1e-7), so a face standing on
        // the plane reaches below it by that
        constexpr double beside = 1e-6;

        double DistanceTo(const gp_Pln &plane, const gp_Pnt &p) { return gp_Vec(plane.Location(), p).Dot(gp_Vec(plane.Axis().Direction())); }

        // the nearest and farthest signed distances of the box's corners from the plane
        std::pair<double, double> DistancesOf(const gp_Pln &plane, const Bnd_Box &box) {
            double x0, y0, z0, x1, y1, z1;
            box.Get(x0, y0, z0, x1, y1, z1);
            double lo = 1e300, hi = -1e300;
            for (const double x : {x0, x1})
                for (const double y : {y0, y1})
                    for (const double z : {z0, z1}) {
                        const double d = DistanceTo(plane, gp_Pnt(x, y, z));
                        lo = std::min(lo, d);
                        hi = std::max(hi, d);
                    }
            return {lo, hi};
        }

        bool IsInPlane(const BRepAdaptor_Curve &c, const gp_Pln &plane) {
            for (int k = 0; k <= 4; ++k)
                if (std::abs(DistanceTo(plane, c.Value(c.FirstParameter() + 0.25 * k * (c.LastParameter() - c.FirstParameter())))) > beside)
                    return false;
            return true;
        }

        // a curved edge reaching the plane without lying in it may touch it inside the edge (a disc's circle tangent to the plane),
        // where OCC's edge/face step finds no contact; a straight edge touches it only at a corner or lies in it
        bool IsTouchedByACurvedEdge(const gp_Pln &plane, const TopoDS_Face &f) {
            for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next()) {
                const TopoDS_Edge &edge = TopoDS::Edge(e.Current());
                if (BRep_Tool::Degenerated(edge))
                    continue;
                const BRepAdaptor_Curve c(edge);
                if (c.GetType() == GeomAbs_Line)
                    continue;
                Bnd_Box box;
                BRepBndLib::Add(edge, box);
                const auto [lo, hi] = DistancesOf(plane, box);
                if (lo <= beside && hi >= -beside && !IsInPlane(c, plane))
                    return true;
            }
            return false;
        }

        // a face in one closed half-space of the plane, crossing it wherever it meets it (a plane not parallel to it, a
        // cylinder whose axis is not: neither is tangent to it), meets a face in the plane only along its own edges; where these
        // are straight or lie in the plane, OCC's edge/face step finds the meeting: the face/face step adds nothing
        bool MeetsOnlyAlongEdges(const gp_Pln &plane, const TopoDS_Face &f, const Bnd_Box &box) {
            const gp_Dir n = plane.Axis().Direction();
            const BRepAdaptor_Surface s(f, false);
            const bool crossing = (s.GetType() == GeomAbs_Plane && std::abs(s.Plane().Axis().Direction().Dot(n)) < 1.0 - Precision::Angular()) ||
                                  (s.GetType() == GeomAbs_Cylinder && std::abs(s.Cylinder().Axis().Direction().Dot(n)) > Precision::Angular());
            if (!crossing)
                return false;
            const auto [lo, hi] = DistancesOf(plane, box);
            return (lo >= -beside || hi <= beside) && !IsTouchedByACurvedEdge(plane, f);
        }

        bool IsEdgeContact(const TopoDS_Face &a, const Bnd_Box &boxA, const TopoDS_Face &b, const Bnd_Box &boxB) {
            const BRepAdaptor_Surface sa(a, false), sb(b, false);
            return (sa.GetType() == GeomAbs_Plane && MeetsOnlyAlongEdges(sa.Plane(), b, boxB)) ||
                   (sb.GetType() == GeomAbs_Plane && MeetsOnlyAlongEdges(sb.Plane(), a, boxA));
        }

        bool IsSameBox(const Bnd_Box &a, const Bnd_Box &b) {
            double a0, a1, a2, a3, a4, a5, b0, b1, b2, b3, b4, b5;
            a.Get(a0, a1, a2, a3, a4, a5);
            b.Get(b0, b1, b2, b3, b4, b5);
            const double t = Precision::Confusion();
            return std::abs(a0 - b0) <= t && std::abs(a1 - b1) <= t && std::abs(a2 - b2) <= t && std::abs(a3 - b3) <= t && std::abs(a4 - b4) <= t &&
                   std::abs(a5 - b5) <= t;
        }

        // on a plane the pre-split split, two faces of different parts are copies of one piece, with one box, or meet only along
        // the edges they share (900 pads' footprints against the plate's top with 900 holes cost OCC's face/face step 0.5 s)
        bool ArePiecesApart(const TopoDS_Face &a, const Bnd_Box &boxA, const TopoDS_Face &b, const Bnd_Box &boxB,
                            const TopTools_DataMapOfShapeInteger &planeOf) {
            const int *pa = planeOf.Seek(a), *pb = planeOf.Seek(b);
            return pa && pb && *pa == *pb && !IsSameBox(boxA, boxB);
        }

        class WithoutEdgeContacts : public BOPDS_Iterator {
            private:
                const TopTools_DataMapOfShapeInteger &planeOf;

            public:
                WithoutEdgeContacts(const Handle(NCollection_BaseAllocator) &allocator, const TopTools_DataMapOfShapeInteger &planeOf)
                    : BOPDS_Iterator(allocator), planeOf(planeOf) {}

            protected:
                void Intersect(const Handle(IntTools_Context) &context, const Standard_Boolean obb, const Standard_Real fuzzy) override {
                    BOPDS_Iterator::Intersect(context, obb, fuzzy);
                    auto &pairs = myLists.ChangeValue(BOPDS_Tools::TypeToInteger(TopAbs_FACE, TopAbs_FACE));
                    std::vector<BOPDS_Pair> kept;
                    for (int i = 0; i < pairs.Length(); ++i) {
                        int a, b;
                        pairs.Value(i).Indices(a, b);
                        const TopoDS_Face &fa = TopoDS::Face(myDS->Shape(a)), &fb = TopoDS::Face(myDS->Shape(b));
                        const Bnd_Box &boxA = myDS->ShapeInfo(a).Box(), &boxB = myDS->ShapeInfo(b).Box();
                        if (!IsEdgeContact(fa, boxA, fb, boxB) && !ArePiecesApart(fa, boxA, fb, boxB, planeOf))
                            kept.push_back(pairs.Value(i));
                    }
                    pairs.Clear();
                    for (const BOPDS_Pair &p : kept)
                        pairs.Append(p);
                }
        };

        // OCC's own initialization, then its candidate pairs found again by the iterator above (the box tree built once more)
        class FillerWithoutEdgeContacts : public BOPAlgo_PaveFiller {
            private:
                const TopTools_DataMapOfShapeInteger &planeOf;

            public:
                explicit FillerWithoutEdgeContacts(const TopTools_DataMapOfShapeInteger &planeOf) : planeOf(planeOf) {}

            protected:
                void Init(const Message_ProgressRange &range) override {
                    BOPAlgo_PaveFiller::Init(range);
                    if (HasErrors())
                        return;
                    WithoutEdgeContacts *pairs = new WithoutEdgeContacts(myAllocator, planeOf);
                    pairs->SetRunParallel(myRunParallel);
                    pairs->SetDS(myDS);
                    pairs->Prepare(myContext, myUseOBB, myFuzzyValue);
                    delete myIterator;
                    myIterator = pairs;
                }
        };

    }

    std::unique_ptr<BOPAlgo_PaveFiller> IntersectedWithoutEdgeContacts(const TopTools_ListOfShape &arguments, const TopTools_ListOfShape &tools,
                                                                       const TopTools_DataMapOfShapeInteger &planeOf, bool parallel) {
        auto filler = std::make_unique<FillerWithoutEdgeContacts>(planeOf);
        TopTools_ListOfShape all = arguments;
        for (const TopoDS_Shape &s : tools)
            all.Append(s);
        filler->SetArguments(all);
        filler->SetRunParallel(parallel);
        filler->Perform();
        if (filler->HasErrors())
            throw std::runtime_error("OCC's intersection stage failed");
        return filler;
    }

}
