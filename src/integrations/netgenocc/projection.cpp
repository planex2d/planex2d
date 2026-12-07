// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/projection.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepAlgo_NormalProjection.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <IntCurvesFace_Intersector.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_HSequenceOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Lin.hxx>
#include <gp_Trsf.hxx>

#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/project.hpp"

namespace planex2d {

    namespace {

        std::vector<double> Hits(IntCurvesFace_Intersector &face, const gp_Pnt &p, const gp_Dir &d) {
            face.Perform(gp_Lin(p, d), -Precision::Infinite(), Precision::Infinite());
            std::vector<double> out;
            for (int i = 1; i <= face.NbPnt(); ++i)
                out.push_back(face.WParameter(i));
            return out;
        }

        gp_Pnt BackOnPlane(const gp_Pnt &p, const AxisSystem &plane, const gp_Dir &d) {
            const gp_Vec n(ToOCC(plane.Normal()));
            return p.Translated(gp_Vec(d) * -(gp_Vec(gp_Pnt(ToOCC(plane.Origin())), p).Dot(n) / gp_Vec(d).Dot(n)));
        }

        bool IsNearest(IntCurvesFace_Intersector &face, const gp_Pnt &m, const AxisSystem &plane, const gp_Dir &d) {
            const gp_Pnt q = BackOnPlane(m, plane, d);
            const double own = std::abs(gp_Vec(q, m).Dot(gp_Vec(d)));
            for (double t : Hits(face, q, d))
                if (std::abs(t) < own - Precision::Confusion())
                    return false;
            return true;
        }

        // the pieces of one object edge meet where the section cut them, at vertices of their own
        TopoDS_Shape Assembled(const std::vector<TopoDS_Shape> &edges, std::vector<TopoDS_Shape> pieces) {
            if (!edges.empty()) {
                Handle(TopTools_HSequenceOfShape) loose = new TopTools_HSequenceOfShape, wires;
                for (const TopoDS_Shape &e : edges)
                    loose->Append(e);
                ShapeAnalysis_FreeBounds::ConnectEdgesToWires(loose, Precision::Confusion(), false, wires);
                for (int i = 1; i <= wires->Length(); ++i)
                    pieces.push_back(wires->Value(i));
            }
            if (pieces.empty())
                throw std::invalid_argument("Projection: the object's projection misses the face");
            return pieces.size() == 1 ? pieces.front() : CompoundOf(pieces);
        }

    }

    TopoDS_Shape ProjectedAlong(const TopoDS_Shape &planar, const AxisSystem &plane, const TopoDS_Face &given, const std::optional<gp_Dir> &direction,
                                bool nearest) {
        const TopoDS_Face face = TopoDS::Face(CopiedForOCC(given));
        const gp_Dir d = direction.value_or(gp_Dir(ToOCC(plane.Normal())));
        if (std::abs(gp_Vec(d).Dot(gp_Vec(ToOCC(plane.Normal())))) <= Precision::Angular())
            throw std::invalid_argument("Projection: the direction lies in the object's plane");
        Bnd_Box box;
        BRepBndLib::Add(planar, box);
        BRepBndLib::Add(face, box);
        const double reach = 2.0 * std::sqrt(box.SquareExtent());
        gp_Trsf back;
        back.SetTranslation(gp_Vec(d) * -reach);
        IntCurvesFace_Intersector hits(face, Precision::Confusion());
        std::vector<TopoDS_Shape> edges, points;
        for (TopExp_Explorer e(planar, TopAbs_EDGE); e.More(); e.Next()) {
            const TopoDS_Shape strip = BRepPrimAPI_MakePrism(BRepBuilderAPI_Transform(e.Current(), back, true).Shape(), gp_Vec(d) * (2.0 * reach)).Shape();
            BRepAlgoAPI_Section section(strip, face, false);
            section.ComputePCurveOn2(true);
            section.Approximation(true);
            section.Build();
            if (!section.IsDone())
                throw std::runtime_error("Projection: OCC's section failed");
            for (TopExp_Explorer x(section.Shape(), TopAbs_EDGE); x.More(); x.Next()) {
                const BRepAdaptor_Curve c(TopoDS::Edge(x.Current()));
                if (nearest && !IsNearest(hits, c.Value(0.5 * (c.FirstParameter() + c.LastParameter())), plane, d))
                    continue;
                ReplaceProperties(x.Current(), PropertiesOf(e.Current()));
                edges.push_back(x.Current());
            }
        }
        for (TopExp_Explorer v(planar, TopAbs_VERTEX, TopAbs_EDGE); v.More(); v.Next()) {
            const gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(v.Current()));
            std::vector<double> ts = Hits(hits, p, d);
            if (nearest && ts.size() > 1)
                ts = {*std::min_element(ts.begin(), ts.end(), [](double a, double b) { return std::abs(a) < std::abs(b); })};
            for (double t : ts) {
                TopoDS_Shape out = BRepBuilderAPI_MakeVertex(p.Translated(gp_Vec(d) * t)).Vertex();
                ReplaceProperties(out, PropertiesOf(v.Current()));
                points.push_back(out);
            }
        }
        return Assembled(edges, points);
    }

    TopoDS_Shape ProjectedAlongNormals(const TopoDS_Shape &planar, const TopoDS_Face &face) {
        std::vector<TopoDS_Shape> edges, points;
        if (TopExp_Explorer(planar, TopAbs_EDGE).More()) {
            BRepAlgo_NormalProjection projection(face);
            for (TopExp_Explorer e(planar, TopAbs_EDGE); e.More(); e.Next())
                projection.Add(e.Current());
            projection.Build();
            if (!projection.IsDone())
                throw std::runtime_error("Projection: OCC's projection along the face's normals failed");
            for (TopExp_Explorer x(projection.Projection(), TopAbs_EDGE); x.More(); x.Next()) {
                ReplaceProperties(x.Current(), PropertiesOf(projection.Ancestor(TopoDS::Edge(x.Current()))));
                edges.push_back(x.Current());
            }
        }
        for (TopExp_Explorer v(planar, TopAbs_VERTEX, TopAbs_EDGE); v.More(); v.Next()) {
            TopoDS_Shape out = OCCPoint(NearestOCC(v.Current(), face).b);
            ReplaceProperties(out, PropertiesOf(v.Current()));
            points.push_back(out);
        }
        return Assembled(edges, points);
    }

}
