// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/shapecheck.hpp"

#include <algorithm>

#include <BRepCheck_Analyzer.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Surface.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>

namespace planex2d {

    namespace {

        // OCC's degenerated flag alone is not trusted: an edge so marked where the surface does not collapse to its vertex
        // is a gap like any edge with one face; nine points along it
        bool IsPointOfItsFace(const TopoDS_Edge &e, const TopoDS_Face &f) {
            if (!BRep_Tool::Degenerated(e))
                return false;
            double t0, t1;
            const Handle(Geom2d_Curve) curve = BRep_Tool::CurveOnSurface(e, f, t0, t1);
            if (curve.IsNull())
                return false;
            const Handle(Geom_Surface) surface = BRep_Tool::Surface(f);
            const TopoDS_Vertex v = TopExp::FirstVertex(e);
            const gp_Pnt at = BRep_Tool::Pnt(v);
            const double tol = std::max(BRep_Tool::Tolerance(e), BRep_Tool::Tolerance(v));
            for (int k = 0; k <= 8; ++k) {
                const gp_Pnt2d uv = curve->Value(t0 + (t1 - t0) * k / 8.0);
                if (surface->Value(uv.X(), uv.Y()).Distance(at) > tol)
                    return false;
            }
            return true;
        }

    }

    ShapeCheck CheckShape(const TopoDS_Shape &shape) {
        TopTools_IndexedDataMapOfShapeListOfShape faces;
        TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, faces);
        size_t free = 0;
        for (int i = 1; i <= faces.Extent(); ++i) {
            const TopTools_ListOfShape &holders = faces(i);
            if (holders.IsEmpty() || (holders.Extent() == 1 && !IsPointOfItsFace(TopoDS::Edge(faces.FindKey(i)), TopoDS::Face(holders.First()))))
                ++free;
        }
        return {BRepCheck_Analyzer(shape).IsValid() == Standard_True, IsEachShellClosed(shape), free};
    }

}
