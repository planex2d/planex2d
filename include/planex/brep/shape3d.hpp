// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/edge3d.hpp"
#include "planex/brep/face3d.hpp"
#include "planex/brep/solid3d.hpp"
#include "planex/brep/vertex3d.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/edge.hpp"
#include "planex/shape/measure.hpp"
#include "planex/shape/split.hpp"

namespace planex2d {

    // curve: in the face's (u, v). A face's curves are all drawn or none is.
    // Drawn: it may cross the face's outline and the other curves anywhere, and the face's split looks for the crossings.
    // Cut: a cut of two surfaces, from one point both shapes share to the next; it meets the outline and the other
    // curves at its ends only.
    // Outline: an edge of another shape's face on this face's surface; it meets this face's outline at vertices.
    // Contact: where two shapes touch along a curve, a cut that need not bound a piece: one that
    // separates nothing stays inside the face
    struct FaceCurve {
        enum class Kind { Drawn, Cut, Outline, Contact };
        uint32_t face = 0;
        Edge curve;
        Kind kind = Kind::Drawn;
    };

    // planex2d's kinds, the point in 3D
    struct TrimRule3d {
        TrimRule::Kind kind = TrimRule::KeepClosest;
        Vector3 point;
    };

    // a piece as Trim reads it (`Part3d::TrimPieceOf`): size its volume (its area where it has none), center its box's centre
    // centre, side 1 where the cutter's normal points, -1 the other, 0 neither
    struct TrimPiece {
        double size = 0.0;
        Vector3 center;
        int side = 0;
    };
    // the pieces the rule drops
    std::vector<size_t> Dropped(const std::vector<TrimPiece> &pieces, const TrimRule3d &rule);

    // a solid a face, or a piece of it, came from: the operand's index and its solid's, with that solid's properties
    struct FaceSource {
        uint32_t operand = 0, solid = 0;
        Properties props;
    };
    // per face, in the order its pieces came
    using FaceSources = std::vector<std::vector<FaceSource>>;

    class Shape3d {
        private:
            std::vector<Edge3d> edges;
            std::vector<Vertex3d> vertices;
            std::vector<Face3d> faces;
            std::vector<Shell3d> shells;
            std::vector<Solid3d> solids;

            std::vector<uint32_t> Cut(const std::vector<FaceCurve> &cuts, const std::vector<Vector3> &shared, const std::vector<uint32_t> &lying,
                                      const std::vector<std::pair<uint32_t, Vector3>> &through, const std::vector<std::pair<uint32_t, Vector3>> &touches,
                                      const std::string &call, FaceSources *sources = nullptr);
            std::optional<Where> LocateAmong(const Vector3 &p, const std::vector<uint32_t> &held) const;
            void CheckPictures(std::vector<std::string> &problems) const;

        public:
            uint32_t Add(Edge3d e) {
                edges.push_back(std::move(e));
                return (uint32_t)edges.size() - 1;
            }
            uint32_t AddVertex(const Vector3 &point) {
                vertices.push_back({point});
                return (uint32_t)vertices.size() - 1;
            }
            uint32_t AddFace(Face3d f) {
                const uint32_t i = (uint32_t)faces.size();
                for (uint32_t e : f.Edges3d())
                    edges[e].faces.push_back(i);
                for (uint32_t e : f.InnerEdges3d())
                    edges[e].faces.push_back(i);
                faces.push_back(std::move(f));
                return i;
            }
            uint32_t AddShell(Shell3d s) {
                shells.push_back(std::move(s));
                return (uint32_t)shells.size() - 1;
            }
            uint32_t AddSolid(Solid3d s) {
                solids.push_back(std::move(s));
                return (uint32_t)solids.size() - 1;
            }
            void SetVertexProps(uint32_t v, Properties p) { vertices[v].props = std::move(p); }
            void SetEdgeProps(uint32_t e, Properties p) { edges[e].props = std::move(p); }
            void SetFaceProps(uint32_t f, Properties p) { faces[f].SetProps(std::move(p)); }
            void ForgetCuts() {
                for (Face3d &f : faces)
                    f.ForgetCuts();
            }
            void SetSolidProps(uint32_t s, Properties p) { solids[s].props = std::move(p); }
            void SetVertexTolerance(uint32_t v, double t) { vertices[v].tolerance = t; }
            void SetFaceTolerance(uint32_t f, double t) { faces[f].SetTolerance(t); }
            // per face the solids holding it, as operand's
            FaceSources Sources(uint32_t operand) const;
            // each solid its faces' sources' properties, merged in the order of operand and solid; only: per solid the one
            // operand whose sources it takes, empty for all
            void TakeSolidProps(const FaceSources &sources, const std::vector<uint32_t> &only = {});
            // other's entities after this shape's, nothing shared (a compound)
            void Add(const Shape3d &other);
            Shape3d &Translate(const Vector3 &v);
            Shape3d &Move(const RigidMotion &g);
            Shape3d &Rotate(const Axis &axis, double degrees) { return Move(RigidMotion::About(axis, degrees)); }
            // the shells' flags stay: the outward side is mirrored with the material
            Shape3d &Mirror(const AxisSystem &plane) {
                for (Vertex3d &p : vertices)
                    p.point = plane.Origin() + Mirrored(p.point - plane.Origin(), plane.Normal());
                for (Edge3d &e : edges)
                    e.Mirror(plane);
                for (Face3d &f : faces)
                    f.Mirror(plane);
                return *this;
            }
            Shape3d &Scale(const Vector3 &p, double s) {
                for (Vertex3d &q : vertices)
                    q.point = p + (q.point - p) * s;
                for (Edge3d &e : edges)
                    e.Scale(p, s);
                for (Face3d &f : faces)
                    f.Scale(p, s);
                return *this;
            }
            Shape3d Translated(const Vector3 &v) const {
                Shape3d s = *this;
                s.Translate(v);
                return s;
            }
            Shape3d Rotated(const Axis &axis, double degrees) const {
                Shape3d s = *this;
                s.Rotate(axis, degrees);
                return s;
            }
            // returns the edges the cuts made
            // shared: the points the shape has in common with the one its cuts come from (the cut of two shapes); its
            // edges get a vertex at each
            // lying: its own edges that lie in a face of the shape the cuts come from; returned with the edges made
            // through: its own edges with a shared point each is known to run through; split there
            // sources: per face, handed on to the faces it becomes
            // touches: points of contact inside a face, its inner vertices
            std::vector<uint32_t> Imprint(const std::vector<FaceCurve> &cuts, const std::vector<Vector3> &shared = {}, const std::vector<uint32_t> &lying = {},
                                          const std::vector<std::pair<uint32_t, Vector3>> &through = {}, FaceSources *sources = nullptr,
                                          const std::vector<std::pair<uint32_t, Vector3>> &touches = {}) {
                return Cut(cuts, shared, lying, through, touches, "Imprint", sources);
            }
            void Split(const std::vector<FaceCurve> &cuts);
            void Trim(const std::vector<FaceCurve> &cuts, const TrimRule3d &rule);
            // per face whether it goes: the pieces of each shell that the edges `made` (by Imprint) separate, all but the one the point lies in
            std::vector<bool> DroppedBeside(const std::vector<uint32_t> &made, const Vector3 &point) const;
            std::vector<std::string> Check() const;
            void RefuseInner(const std::string &call) const;
            // an edge as a message names it: its id, or its index where it has none
            std::string EdgeText(uint32_t e) const {
                const Properties &p = Edges()[e].props;
                return p && p->id ? *p->id : std::to_string(e);
            }
            // a face as a message names it: its id, or its index where it has none
            std::string FaceText(uint32_t f) const {
                const Properties &p = Faces()[f].Domain().Props();
                return p && p->id ? *p->id : std::to_string(f);
            }
            std::vector<Vector3> VertexPoints() const {
                std::vector<Vector3> out;
                for (const Vertex3d &v : vertices)
                    out.push_back(v.point);
                return out;
            }
            // the two faces use one edge
            bool AreJoined(uint32_t f, uint32_t g) const;
            // the two faces, each alone, cut each other
            bool FacesCross(uint32_t f, uint32_t g) const;
            std::vector<Shell3d> Pieces(const Shell3d &shell, const std::vector<uint32_t> &cuts) const;
            std::optional<Where> Locate(const Vector3 &p) const;
            // the solids go; after it each shell faces out of the material it bounded
            void Disassemble();
            // the shape disassembled
            void Assemble();
            // the flags facing out of the material; groups apart: a face may be in two groups' shells
            // groupOf: per solid made, its group
            // joined: per group, at an edge its faces use more than twice, the pairs of faces joined there (all of them else)
            void Assemble(const std::vector<std::vector<OrientedFace>> &groups, std::vector<uint32_t> *groupOf = nullptr,
                          const std::vector<std::map<uint32_t, std::vector<std::pair<uint32_t, uint32_t>>>> *joined = nullptr);
            std::vector<std::optional<Where>> Sides(const std::vector<Shell3d> &pieces, const Shape3d &other) const;
            // along: the use runs along the edge, as the shell faces it
            std::map<uint32_t, std::vector<std::pair<uint32_t, bool>>> EdgeUses(const Shell3d &shell) const;
            // each shell of no solid turned face by face so that two faces sharing an edge run it opposite ways (a sheet has
            // no material side: its first face's way kept); a shell that cannot be (a one-sided band) kept as it is
            void OrientSheets();
            bool RunsAlong(uint32_t face, const Edge &picture) const;
            // the face's normal out of the material is minus its map's: by its first use in a shell, and that shell's in a solid
            bool IsTurned(uint32_t face) const;
            std::optional<double> ShellVolume(uint32_t shell) const { return shells[shell].Volume(*this); }
            std::optional<double> SolidVolume(uint32_t solid) const { return solids[solid].Volume(*this); }
            const std::vector<Edge3d> &Edges() const { return edges; }
            const std::vector<Face3d> &Faces() const { return faces; }
            const std::vector<Shell3d> &Shells() const { return shells; }
            const std::vector<Solid3d> &Solids() const { return solids; }
            const std::vector<Vertex3d> &Vertices() const { return vertices; }
    };

}
