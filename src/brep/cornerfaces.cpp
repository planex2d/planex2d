// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/cornerfaces.hpp"

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>

#include "planex/brep/drawncurves.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/core/properties.hpp"

namespace planex2d {

    namespace {

        uint32_t VertexAt(const Shape3d &s, const Vector3 &p) {
            const auto isNearer = [&](const Vertex3d &a, const Vertex3d &b) { return Norm(a.point - p) < Norm(b.point - p); };
            return (uint32_t)(std::min_element(s.Vertices().begin(), s.Vertices().end(), isNearer) - s.Vertices().begin());
        }

    }

    void CornerFaces::Draw(const Shape3d &s, std::vector<FaceCurve> &drawn) {
        for (size_t c = 0; c < corners.size(); ++c)
            for (size_t b = 0; b < corners[c]->borders.size(); ++b) {
                const CornerDome::Border &border = corners[c]->borders[b];
                if (!border.face)
                    continue;
                Shape3d curve;
                curve.Add(Edge3d{border.curve, curve.AddVertex(corners[c]->points[border.from]), curve.AddVertex(corners[c]->points[border.to]), {}, nullptr});
                const std::optional<std::vector<Edge>> pictures = DrawnCurve(curve, 0).PicturesOn(s.Faces()[*border.face]);
                if (!pictures)
                    throw std::invalid_argument("Fillet: a corner's border on face " + std::to_string(*border.face) + " could not be drawn");
                const Properties number = ChangedProperties(nullptr, [&](ShapeProperties &q) { q.cut = (uint32_t)drawnBorders.size(); });
                for (Edge picture : *pictures) {
                    SetProps(picture, number);
                    drawn.push_back({*border.face, std::move(picture), FaceCurve::Kind::Drawn});
                }
                drawnBorders.push_back({c, b});
            }
    }

    void CornerFaces::Find(Shape3d &cut, const std::vector<uint32_t> &made) {
        pieces.assign(drawnBorders.size(), {});
        for (const Face3d &f : cut.Faces())
            for (const Edge &e : f.Domain().Edges().Edges())
                if (const Properties &q = PropsOf(e); q && q->edge3d && q->cut && *q->cut < pieces.size() && std::ranges::count(made, *q->edge3d) > 0 && isPiece.insert(*q->edge3d).second)
                    pieces[*q->cut].push_back(*q->edge3d);
        cut.ForgetCuts();
        for (const std::shared_ptr<const CornerDome> &c : corners)
            for (const CornerDome::Border &b : c->borders)
                if (b.insteadOf) {
                    const std::array<uint32_t, 2> ends{VertexAt(cut, c->points[b.to]), VertexAt(cut, c->points[c->borders[*b.insteadOf].to])};
                    for (uint32_t e = 0; e < (uint32_t)cut.Edges().size(); ++e)
                        if (std::minmax(cut.Edges()[e].start, cut.Edges()[e].end) == std::minmax(ends[0], ends[1]))
                            isCovered.insert(e);
                }
    }

    std::vector<CornerFaces::New> CornerFaces::Build(size_t corner, const Shape3d &cut, Shape3dBuilder &builder, const std::array<Beside, 2> &beside, uint32_t first, const std::vector<bool> &isDropped,
                                                     const std::vector<uint32_t> &index) const {
        const CornerDome &dome = *corners[corner];
        // the tip, the contact lines' ends and the ends of what is drawn are vertices of the imprint
        std::vector<bool> isImprinted(dome.points.size(), false);
        isImprinted[0] = isImprinted[1] = isImprinted[2] = true;
        for (const CornerDome::Border &b : dome.borders)
            if (b.face)
                isImprinted[b.from] = isImprinted[b.to] = true;
        std::vector<uint32_t> at;
        for (size_t k = 0; k < dome.points.size(); ++k)
            at.push_back(isImprinted[k] ? VertexAt(cut, dome.points[k]) : builder.AddVertex(dome.points[k]));
        std::vector<std::vector<std::array<uint32_t, 3>>> edgesOf(dome.borders.size());
        for (size_t i = 0; i < drawnBorders.size(); ++i)
            if (drawnBorders[i][0] == corner)
                for (const uint32_t e : pieces[i])
                    edgesOf[drawnBorders[i][1]].push_back({e, cut.Edges()[e].start, cut.Edges()[e].end});
        for (size_t b = 0; b < dome.borders.size(); ++b) {
            const CornerDome::Border &border = dome.borders[b];
            if (border.face && edgesOf[b].empty())
                throw std::invalid_argument("Fillet: a corner's border on face " + std::to_string(*border.face) + " was lost in the imprint");
            if (border.face)
                continue;
            if (border.insteadOf) {
                const CornerDome::Border &drawn = dome.borders[*border.insteadOf];
                std::optional<uint32_t> wall;
                for (const auto &[e, start, end] : edgesOf[*border.insteadOf]) {
                    for (const uint32_t f : cut.Edges()[e].faces)
                        if (!isDropped[f])
                            wall = f;
                    builder.TakeOut(e);
                }
                Shape3d curve;
                curve.Add(Edge3d{border.curve, curve.AddVertex(dome.points[border.from]), curve.AddVertex(dome.points[border.to]), {}, nullptr});
                const std::optional<std::vector<Edge>> picture = wall ? DrawnCurve(curve, 0).PicturesOn(cut.Faces()[*wall]) : std::nullopt;
                if (!picture || picture->size() != 1)
                    throw std::invalid_argument("Fillet: a corner's border on face " + std::to_string(*drawn.face) + " could not be drawn");
                const uint32_t e = builder.AddEdge(at[border.from], at[border.to], index[*wall]);
                builder.AddPicture(index[*wall], {picture->front(), e, at[border.from], at[border.to], {}});
                edgesOf[b].push_back({e, at[border.from], at[border.to]});
                continue;
            }
            const uint32_t e = builder.AddEdge(at[border.from], at[border.to], border.side ? beside[*border.side].face : first);
            edgesOf[b].push_back({e, at[border.from], at[border.to]});
            if (!border.side)
                continue;
            const Beside &fillet = beside[*border.side];
            const Vertex from = NearestCopy(fillet.map, dome.points[border.from], fillet.middle);
            const std::optional<std::vector<Edge>> picture = fillet.isChamfer ? std::vector<Edge>{Line(from, NearestCopy(fillet.map, dome.points[border.to], from))}
                                                                              : ssi::CurvePicture(fillet.map, std::get<FreeSpline3d>(border.curve).curve, from);
            if (!picture || picture->size() != 1)
                throw std::invalid_argument("Fillet: a corner's border on the fillet beside it could not be drawn near " + PointText(dome.points[border.to]));
            fillet.pictures.push_back({picture->front(), e, at[border.from], at[border.to], {}});
        }
        std::vector<New> out;
        for (const CornerDome::Patch &patch : dome.patches) {
            New made{patch.map, {}, false, 0};
            if (patch.isAtTip)
                made.pictures.push_back({Line({0.0, 0.0}, {patch.map.uScale, 0.0}), std::nullopt, at[0], at[0], {}});
            for (const CornerDome::Side &side : patch.around) {
                const CornerDome::Border &border = dome.borders[side.border];
                const Vertex along = side.to - side.from;
                const auto onPatch = [&](uint32_t v) {
                    if (v == at[border.from] || v == at[border.to])
                        return v == at[border.from] ? side.from : side.to;
                    return side.from + along * (Dot(patch.map.ToUV(cut.Vertices()[v].point) - side.from, along) / Dot(along, along));
                };
                for (const auto &[e, start, end] : edgesOf[side.border])
                    made.pictures.push_back({Line(onPatch(start), onPatch(end)), e, start, end, {}});
                if (!border.side)
                    continue;
                // tangent to the fillet along the border: it faces the way the fillet does
                const Beside &fillet = beside[*border.side];
                const Vertex middle = (side.from + side.to) * 0.5;
                const Vector3 out = Normal(fillet.map, NearestCopy(fillet.map, patch.map.ToXYZ(middle), fillet.middle));
                made.isReversed = (Dot(patch.map.Normal(middle), out) > 0.0) == fillet.isReversed;
                made.side = *border.side;
            }
            out.push_back(std::move(made));
        }
        return out;
    }

}
