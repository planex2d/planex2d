// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/edge3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/brep/solid3d.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/edge.hpp"
#include "planex/shape/face.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    class Shape3dBuilder {
        public:
            // a linked picture runs in its edge's direction where the edge's ends differ; around a closed edge it may run
            // either way
            // box: the course's box once asked (a picture whose edge changes starts again without one)
            struct Picture {
                Edge edge;
                std::optional<uint32_t> link;
                uint32_t from = 0, to = 0;
                std::optional<BBox3> box;
            };

        private:
            // isLying: the edge lies in a face of the other shape: reported with the cuts, never dropped as one
            // isContact: a cut that separates nothing stays inside its face
            // isTouched: a face of it dropped, or an edge of a second shape joined to it (`JoinCopies`)
            struct Course {
                uint32_t start = 0, end = 0, creator = 0;
                bool isCut = false;
                bool isLying = false;
                Properties props;
                bool isContact = false;
                double tolerance = 0.0;
                bool isTouched = false;
            };

            std::string call;
            std::vector<Vector3> points;
            std::vector<bool> isMerged;
            std::vector<Properties> pointProps;
            std::vector<double> pointTolerance;
            std::vector<SurfaceMap> maps;
            std::vector<std::vector<Picture>> faces;
            // per face beside its outline: the edges inside it and its vertices inside it, each with its (u, v)
            std::vector<std::vector<Picture>> inner;
            std::vector<std::vector<std::pair<uint32_t, Vertex>>> innerVertices;
            std::set<uint32_t> contactCuts;
            std::vector<Properties> faceProps;
            std::vector<double> faceTolerance;
            FaceSources faceSources;
            // none: removed by a cleanup
            std::vector<std::optional<Course>> edges;
            std::vector<Edge3d> freeEdges;
            std::vector<Shell3d> shells;
            // per shell: it lost a face when it was taken over
            std::vector<bool> isOpened;
            std::vector<Solid3d> solids;

            std::vector<const SurfaceMap *> MapsOf(const std::vector<uint32_t> &links) const;
            void CleanFace(size_t f, std::vector<bool> &pending);
            void Split(uint32_t link, const std::vector<std::pair<Vertex, uint32_t>> &cuts, size_t f, std::vector<bool> &pending);
            void Merge(uint32_t link, std::vector<bool> &pending);
            uint32_t VertexAt(uint32_t face, const Vertex &uv);
            void SplitPoleLines(uint32_t face, const Wire &cutters);
            std::vector<uint32_t> Separate(uint32_t face, const Face &domain);
            const Picture &PictureOf(uint32_t edge) const;

        public:
            explicit Shape3dBuilder(std::string call) : call(std::move(call)) {}
            // isDropped: per face, empty for none; sources: per face of s, empty for none
            Shape3dBuilder(const Shape3d &s, std::string call, const std::vector<bool> &isDropped = {}, const FaceSources &sources = {});

            // props and tolerance: the entity's own; one made by an operation has none
            uint32_t AddVertex(const Vector3 &p, Properties props = nullptr, double tolerance = 0.0) {
                points.push_back(p);
                isMerged.push_back(false);
                pointProps.push_back(std::move(props));
                pointTolerance.push_back(tolerance);
                return (uint32_t)points.size() - 1;
            }
            uint32_t AddEdge(uint32_t start, uint32_t end, uint32_t creator, Properties props = nullptr, double tolerance = 0.0) {
                edges.push_back(Course{start, end, creator, false, false, std::move(props), false, tolerance});
                return (uint32_t)edges.size() - 1;
            }
            void AddFreeEdge(Edge3d e) { freeEdges.push_back(std::move(e)); }
            void AddFace(const SurfaceMap &map, std::vector<Picture> pictures, Properties props = nullptr, std::vector<FaceSource> sources = {}, double tolerance = 0.0) {
                maps.push_back(map);
                faces.push_back(std::move(pictures));
                inner.emplace_back();
                innerVertices.emplace_back();
                faceProps.push_back(std::move(props));
                faceSources.push_back(std::move(sources));
                faceTolerance.push_back(tolerance);
            }
            void MarkLying(uint32_t edge) { edges[edge]->isLying = true; }
            // a second shape's faces use the face from now on: its edges' copies are joined (`JoinCopies`)
            void MarkTouched(uint32_t face) {
                for (const Picture &p : faces[face])
                    if (p.link)
                        edges[*p.link]->isTouched = true;
            }
            void MarkContact(uint32_t cut) { contactCuts.insert(cut); }
            void AddInnerVertex(uint32_t face, const Vector3 &p, const Vertex &uv) { innerVertices[face].emplace_back(AddVertex(p), uv); }
            // the edge gone, with its pictures in every face
            void TakeOut(uint32_t edge) {
                for (std::vector<Picture> &pictures : faces)
                    std::erase_if(pictures, [&](const Picture &p) { return p.link && *p.link == edge; });
                edges[edge] = std::nullopt;
            }
            void AddPicture(uint32_t face, Picture p);
            uint32_t SplitEdge(uint32_t edge, const Vector3 &x);
            std::optional<uint32_t> EdgeBetween(uint32_t a, uint32_t b) const;
            uint32_t AddShell(Shell3d s) {
                shells.push_back(std::move(s));
                isOpened.push_back(false);
                return (uint32_t)shells.size() - 1;
            }
            // a new face in the place of a dropped one of s, the shape the builder took over: linked by every shell that linked the dropped one,
            // turned as that shell turns it; isReversed: the new face's flag where `Shape3d::IsTurned` gives the dropped one's
            void Replace(const Shape3d &s, uint32_t dropped, uint32_t face, bool isReversed);
            void AddSolid(Solid3d s) { solids.push_back(std::move(s)); }

            // a shape's cut: SplitEdges and SplitAt once, then per face SplitOutline, WithOutline and Cut
            void SplitEdges(const std::vector<std::pair<uint32_t, Vector3>> &through);
            bool SplitAt(const std::vector<Vector3> &shared);
            Wire SplitOutline(uint32_t face, const Wire &cutter);
            Wire WithOutline(uint32_t face, const Wire &cuts, const Wire &outlines) const;
            std::vector<uint32_t> Cut(uint32_t face, const Wire &cutter, bool isSearched);
            // isDropped: per face of other; sources: per face of other, empty for none
            void Join(const Shape3d &other, const std::vector<bool> &isDropped, bool isInsideOut, const FaceSources &sources = {});

            // the copies of an edge that parts meeting only along it hold one each, joined again where one of them is touched
            void JoinCopies();

            // the shells whose faces use one edge become one shell, their faces in the shells' order
            void JoinShells();

            void Clean();
            // cuts: the edges AddCut's courses became; sources: per face built
            Shape3d Build(std::vector<uint32_t> *cuts = nullptr, FaceSources *sources = nullptr) const;
    };

    std::vector<Edge> Pieces(const Edge &e, const std::vector<Vertex> &at);
    // the curve between two of its fractions
    Curve3d StretchOf(const Curve3d &c, double from, double to, const std::string &call);
    Shape3d ShellsOf(const Shape3d &s, const std::vector<uint32_t> &faces);
    Shape3d SolidsOf(const Shape3d &s, const std::vector<uint32_t> &solids, const std::string &call);
    Shape3d CurvesOf(const Shape3d &s, const std::vector<uint32_t> &edges);
    Shape3d EndsJoined(const Shape3d &curves);
    std::optional<double> GapWithin(const Shape3d &s, double tol);

}
