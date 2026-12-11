// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/shapeexport.hpp"

#include <stdexcept>

namespace planex2d {

    // every face from its own edges, so faces touching at points stay apart
    static TopoDS_Compound OCCFacesOfGroup(BRep_Builder &builder, const Shape::ExportPlan &plan, uint32_t k, const std::vector<ExportEdge> &out, size_t nverts) {
        TopoDS_Compound faces;
        builder.MakeCompound(faces);
        const std::vector<std::vector<size_t>> &groupFaces = plan.facesOfGroup[k];
        std::vector<std::vector<size_t>> facesOf(plan.edges.Size());
        for (size_t f = 0; f < groupFaces.size(); ++f)
            for (size_t i : groupFaces[f])
                facesOf[i].push_back(f);
        std::vector<std::vector<ExportEdge>> own(groupFaces.size());
        for (const ExportEdge &e : out)
            for (size_t f : facesOf[e.source])
                own[f].push_back(e);
        for (const std::vector<ExportEdge> &edgesOfFace : own)
            AddFaces(builder, faces, BuildFaces(edgesOfFace, BuildLoops(edgesOfFace, nverts), plan.groupProps[k]));
        return faces;
    }

    // a wire edge on no face but inside one is an internal edge of that face, which the mesh follows
    static void AddInnerEdges(BRep_Builder &builder, const TopoDS_Compound &faces, const std::vector<const ExportEdge *> &inner, const Wire &c) {
        for (TopExp_Explorer f(faces, TopAbs_FACE); f.More(); f.Next()) {
            TopoDS_Face face = TopoDS::Face(f.Current());
            for (const ExportEdge *e : inner) {
                const Vertex m = MidPointOf(c[e->source]);
                BRepClass_FaceClassifier where(face, gp_Pnt(m.x, m.y, 0.0), Precision::Confusion());
                if (where.State() != TopAbs_IN)
                    continue;
                // OCC's way, as its Booleans leave one: the edge internal, its wire forward (an internal wire fails OCC's check)
                TopoDS_Wire w;
                builder.MakeWire(w);
                builder.Add(w, e->edge.Oriented(TopAbs_INTERNAL));
                face.Free(true);
                builder.Add(face, w);
            }
        }
    }

    std::vector<TopoDS_Shape> ToOCCParts(const Shape &shape, const ArcFit &arcs,
                                         const SplineFit &fit, const Cleanup &cleanup,
                                         bool wires, std::vector<MadeEdge> *edgeOf) {
        const Shape::ExportPlan plan = shape.Export(arcs, fit, cleanup);
        const Wire &c = plan.edges;
        const size_t groups = plan.groupProps.size();
        size_t nverts;
        std::vector<ExportEdge> out = ExportEdges(c, false, nverts, plan.reverse);
        std::vector<std::vector<ExportEdge>> byPart(plan.parts);
        for (const ExportEdge &e : out)
            for (uint32_t p : plan.partsOf[e.source])
                byPart[p].push_back(e);
        BRep_Builder builder;
        TopoDS_Compound all;
        builder.MakeCompound(all);
        std::vector<const ExportEdge *> inner;
        for (const ExportEdge &e : out)
            if (!plan.IsOnGroup(e.source))
                inner.push_back(&e);
        for (uint32_t k = 0; k < groups; ++k) {
            if (byPart[k].empty())
                continue;
            const TopoDS_Compound faces = OCCFacesOfGroup(builder, plan, k, out, nverts);
            AddInnerEdges(builder, faces, inner, c);
            AddFaces(builder, all, faces);
        }
        for (size_t k = groups; wires && k < byPart.size(); ++k)
            for (const Loop &loop : BuildLoops(byPart[k], nverts))
                builder.Add(all, MakeOCCWire(byPart[k], loop, false));
        std::vector<TopoDS_Shape> made;
        if (edgeOf)
            for (const ExportEdge &e : out)
                made.push_back(e.edge);
        TopoDS_Shape placed = Placed(all, c.Axes(), made);
        if (edgeOf) {
            edgeOf->assign(c.Size(), {});
            for (size_t k = 0; k < out.size(); ++k) {
                MadeEdge &m = (*edgeOf)[out[k].source];
                if (m.edge.IsNull())
                    m = {TopoDS::Edge(made[k]), out[k].pieces.front().second, {}};
                else
                    m.secondHalf = TopoDS::Edge(made[k]);
            }
        }
        ApplyIdentifications(placed, c.Axes(), plan.ids);
        std::vector<TopoDS_Shape> parts;
        for (TopoDS_Iterator it(placed); it.More(); it.Next())
            parts.push_back(it.Value());
        return parts;
    }

    TopoDS_Shape ToOCCShape(const Shape &shape, const ArcFit &arcs, const SplineFit &fit,
                            const Cleanup &cleanup, bool wires) {
        std::vector<TopoDS_Shape> parts = ToOCCParts(shape, arcs, fit, cleanup, wires);
        if (parts.empty())
            throw std::runtime_error("no edges to export");
        return OneOrCompound(parts);
    }

}
