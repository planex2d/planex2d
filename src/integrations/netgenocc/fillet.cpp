// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/fillet.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>

#include <BRepAdaptor_Curve.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepLib.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <Standard_Failure.hxx>
#include <Precision.hxx>
#include <TColgp_Array1OfPnt2d.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Pnt2d.hxx>

#include "planex/core/config.hpp"
#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"

namespace planex2d {

    namespace {

        std::string Ids(const std::vector<PickedEdge> &edges, const std::vector<size_t> &which) {
            std::string out;
            for (size_t k : which)
                out += (out.empty() ? "" : ", ") + edges[k].id;
            return "(" + out + ")";
        }

        template <class Builder>
        std::vector<std::vector<size_t>> ByContour(const Builder &b, const std::vector<PickedEdge> &edges) {
            std::vector<std::vector<size_t>> out((size_t)b.NbContours());
            for (size_t k = 0; k < edges.size(); ++k)
                if (const int ic = b.Contour(edges[k].edge); ic > 0)
                    out[(size_t)ic - 1].push_back(k);
            return out;
        }

        template <class Builder>
        bool Builds(Builder &b) {
            try {
                b.Build();
                return b.IsDone();
            } catch (const Standard_Failure &) {
                return false;
            }
        }

        // the new faces in the order the edges were given, each chain along OCC's run of it
        template <class Builder>
        void NumberRounds(Builder &b, const std::vector<PickedEdge> &edges, const std::string &scope) {
            std::vector<int> chains;
            for (const PickedEdge &e : edges)
                if (const int ic = b.Contour(e.edge); ic > 0 && std::ranges::find(chains, ic) == chains.end())
                    chains.push_back(ic);
            int n = 0;
            for (int ic : chains)
                for (int j = 1; j <= b.NbEdges(ic); ++j)
                    for (const TopoDS_Shape &f : b.Generated(b.Edge(ic, j)))
                        if (f.ShapeType() == TopAbs_FACE && IdOf(f).empty())
                            SetIdOf(f, scope + ".Face." + std::to_string(++n));
        }

        // a seam (where a face meets itself), a pole or a smooth joint (faces meeting tangentially) has no corner: left out
        // with a warning, an error when nothing else is left
        std::vector<PickedEdge> WithCorners(const std::string &call, const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(solid, TopAbs_EDGE, TopAbs_FACE, owners);
            std::vector<PickedEdge> kept;
            std::string flat;
            for (const PickedEdge &e : edges) {
                const TopTools_ListOfShape &faces = owners.FindFromKey(e.edge);
                const bool smooth = faces.Extent() == 2 && BRepLib::ContinuityOfFaces(e.edge, TopoDS::Face(faces.First()), TopoDS::Face(faces.Last()),
                                                                                      Precision::Angular()) >= GeomAbs_G1;
                const char *why = BRep_Tool::Degenerated(e.edge) ? "a pole" : faces.Extent() == 1 ? "a seam" : smooth ? "a smooth joint" : nullptr;
                if (why)
                    flat += (flat.empty() ? "" : ", ") + e.id + " (" + why + ")";
                else
                    kept.push_back(e);
            }
            if (flat.empty())
                return kept;
            if (kept.empty())
                throw std::invalid_argument(call + ": " + flat + ": no corner there (a seam is where a face meets itself, a smooth "
                                                   "joint where faces meet tangentially)");
            Warning() << call << ": left out " << flat << ": no corner there";
            return kept;
        }

        // OCC makes every chain or none: after a failure each chain is tried alone, one more run each
        template <class Builder, class Add>
        TopoDS_Shape Built(const std::string &call, const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges, const std::string &scope,
                           Add add) {
            std::vector<size_t> all(edges.size());
            std::iota(all.begin(), all.end(), 0);
            Builder b(solid);
            try {
                add(b, all);
            } catch (const Standard_Failure &e) {
                throw std::invalid_argument(call + ": OCC cannot take the edges " + Ids(edges, all) + ": " + e.GetMessageString());
            }
            if (Builds(b)) {
                PropagateProperties(b, solid);
                NumberRounds(b, edges, scope);
                return b.Shape();
            }
            std::string failing;
            for (const std::vector<size_t> &chain : ByContour(b, edges)) {
                Builder alone(solid);
                add(alone, chain);
                if (!Builds(alone))
                    failing += (failing.empty() ? "" : ", ") + Ids(edges, chain);
            }
            if (failing.empty())
                throw std::invalid_argument(call + ": each chain fits alone, but OCC cannot make them together; make them in separate calls");
            throw std::invalid_argument(call + ": OCC cannot make the chains through " + failing + "; a smaller size may fit");
        }

        double LengthOf(const TopoDS_Edge &e) { return GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e)); }

        TopoDS_Vertex StartOf(const BRepFilletAPI_MakeFillet &b, int ic, int j) {
            if (j == 1)
                return b.FirstVertex(ic);
            TopoDS_Vertex shared;
            TopExp::CommonVertex(b.Edge(ic, j - 1), b.Edge(ic, j), shared);
            return shared;
        }

        // the point's place along the chain from its first vertex, as a fraction of the chain's length
        std::optional<double> RelativeAbscissa(const BRepFilletAPI_MakeFillet &b, int ic, const gp_Pnt &p) {
            double before = 0.0;
            for (int j = 1; j <= b.NbEdges(ic); ++j) {
                const TopoDS_Edge &e = b.Edge(ic, j);
                const double length = LengthOf(e);
                double t0, t1;
                const Handle(Geom_Curve) curve = BRep_Tool::Curve(e, t0, t1);
                GeomAPI_ProjectPointOnCurve on(p, curve, t0, t1);
                if (on.NbPoints() > 0 && on.LowerDistance() <= std::max(BRep_Tool::Tolerance(e), 1e-9 * std::max(1.0, length))) {
                    const double start = BRep_Tool::Parameter(StartOf(b, ic, j), e);
                    const double along = GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e), std::min(start, on.LowerDistanceParameter()),
                                                                      std::max(start, on.LowerDistanceParameter()));
                    return (before + along) / b.Length(ic);
                }
                before += length;
            }
            return std::nullopt;
        }

        // between the given radii OCC interpolates; before the first and after the last the radius stays, across the seam of
        // a closed chain it runs straight from the last to the first
        TColgp_Array1OfPnt2d RadiusLaw(std::vector<gp_Pnt2d> at, bool closed) {
            std::sort(at.begin(), at.end(), [](const gp_Pnt2d &a, const gp_Pnt2d &c) { return a.X() < c.X(); });
            const gp_Pnt2d first = at.front(), last = at.back();
            const double span = 1.0 - last.X() + first.X();
            const double seam = closed && span > 0.0 ? last.Y() + (first.Y() - last.Y()) * (1.0 - last.X()) / span : first.Y();
            if (first.X() > 0.0)
                at.insert(at.begin(), gp_Pnt2d(0.0, closed ? seam : first.Y()));
            if (last.X() < 1.0)
                at.push_back(gp_Pnt2d(1.0, closed ? seam : last.Y()));
            TColgp_Array1OfPnt2d law(1, (int)at.size());
            for (size_t k = 0; k < at.size(); ++k)
                law.SetValue((int)k + 1, at[k]);
            return law;
        }

        void CheckRadiiOnChains(const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges, const std::vector<RadiusAt> &radii) {
            BRepFilletAPI_MakeFillet b(solid);
            for (const PickedEdge &e : edges)
                if (b.Contour(e.edge) == 0)
                    b.Add(e.edge);
            for (const RadiusAt &r : radii) {
                bool on = false;
                for (int ic = 1; ic <= b.NbContours() && !on; ++ic)
                    on = RelativeAbscissa(b, ic, r.point).has_value();
                if (!on)
                    throw std::invalid_argument("Fillet: the point (" + NumberText(r.point.X()) + ", " + NumberText(r.point.Y()) + ", " +
                                                NumberText(r.point.Z()) + ") lies on none of the chains; give points on the edges to round");
            }
        }

    }

    TopoDS_Shape Filleted(const TopoDS_Shape &solid, const std::vector<PickedEdge> &given, double r, const std::string &scope) {
        const std::vector<PickedEdge> edges = WithCorners("Fillet", solid, given);
        return Built<BRepFilletAPI_MakeFillet>("Fillet", solid, edges, scope, [&](BRepFilletAPI_MakeFillet &b, const std::vector<size_t> &which) {
            for (size_t k : which)
                if (b.Contour(edges[k].edge) == 0)
                    b.Add(r, edges[k].edge);
        });
    }

    TopoDS_Shape Filleted(const TopoDS_Shape &solid, const std::vector<PickedEdge> &given, const std::vector<RadiusAt> &radii,
                          const std::string &scope) {
        const std::vector<PickedEdge> edges = WithCorners("Fillet", solid, given);
        CheckRadiiOnChains(solid, edges, radii);
        return Built<BRepFilletAPI_MakeFillet>("Fillet", solid, edges, scope, [&](BRepFilletAPI_MakeFillet &b, const std::vector<size_t> &which) {
            for (size_t k : which)
                if (b.Contour(edges[k].edge) == 0)
                    b.Add(edges[k].edge);
            for (int ic = 1; ic <= b.NbContours(); ++ic) {
                std::vector<gp_Pnt2d> at;
                for (const RadiusAt &r : radii)
                    if (const std::optional<double> u = RelativeAbscissa(b, ic, r.point))
                        at.emplace_back(*u, r.r);
                if (at.empty()) {
                    std::vector<size_t> mine;
                    for (size_t k : which)
                        if (b.Contour(edges[k].edge) == ic)
                            mine.push_back(k);
                    throw std::invalid_argument("Fillet: the chain through " + Ids(edges, mine) + " has no radius; give a point on it "
                                                "with its radius");
                }
                b.SetRadius(RadiusLaw(at, b.Closed(ic)), ic, 1);
            }
        });
    }

    TopoDS_Shape Chamfered(const TopoDS_Shape &solid, const std::vector<PickedEdge> &given, double d, const std::optional<double> &d2,
                           const std::optional<double> &angle, const std::string &scope) {
        const std::vector<PickedEdge> edges = WithCorners("Chamfer", solid, given);
        return Built<BRepFilletAPI_MakeChamfer>("Chamfer", solid, edges, scope, [&](BRepFilletAPI_MakeChamfer &b, const std::vector<size_t> &which) {
            for (size_t k : which) {
                const PickedEdge &e = edges[k];
                if (b.Contour(e.edge) != 0)
                    continue;
                if (angle)
                    b.AddDA(d, *angle * std::numbers::pi / 180.0, e.edge, e.first);
                else if (d2)
                    b.Add(d, *d2, e.edge, e.first);
                else
                    b.Add(d, e.edge);
            }
        });
    }

}
