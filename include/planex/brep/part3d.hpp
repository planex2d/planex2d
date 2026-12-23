// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/objectid.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/vector3.hpp"
#include "planex/wire/propagation.hpp"

namespace planex2d {

    enum class Kind3d { Solid, Face, Edge, Vertex };

    // inertia: about center; axis: a point on it and its direction; angle and halfAngle in degrees
    struct Measured3d {
        std::string type;
        uint32_t solids = 0, faces = 0, edges = 0;
        double volume = 0.0, area = 0.0, length = 0.0;
        Vector3 center;
        std::array<std::array<double, 3>, 3> inertia{};
        BBox3 box;
        std::optional<Vector3> direction, normal;
        std::optional<std::array<Vector3, 2>> axis;
        std::optional<double> radius, radius2, halfAngle, angle;
    };

    enum class Combination { Unify, Subtract, Intersect, Glue, Compound };

    // px3's part on the own kernel: the shape, the part's id and the scope of the call that made it. Its solids, faces,
    // edges and vertices are the shape's, in its order; one without an id is named by its place in that list
    class Part3d {
        public:
            Part3d(Shape3d shape, std::string scope);
            // px3's Booleans and Compound: the parts folded from the left, an id a part shares with one before it put under
            // scope and the part's place (scope.2.Box.1.Face.6), the pieces of a split element numbered under its id, what the
            // call makes under scope
            static Part3d Combined(Combination how, std::vector<Part3d> parts, const std::string &scope);
            // px3's Fillet and Chamfer: this part's shape after rounding the edges, its scope kept, a new id; split pieces numbered
            // under their ids; the new faces under scope in the order of the edges' tangent chains (a face lying on both faces
            // of a chain's edge), the rest in the list's order; new edges and vertices under scope
            Part3d Rounded(Shape3d result, const std::vector<uint32_t> &edges, const std::string &scope) const;
            // px3's Shell, Thickness and ThickSurface: the shape made from this part's, a new id, the scope this part's (isNew:
            // scope); split pieces numbered under their ids; the new faces `first` under scope first, in its order, then the
            // other new faces, edges and vertices in the lists' order
            Part3d Featured(Shape3d result, const std::vector<uint32_t> &first, const std::string &scope, bool isNew) const;
            // parts apart as one split: the pieces of an element (of the ids in only, all where none) numbered across them;
            // faceBoxes: each part's `FaceOrderBoxes` where already known
            static void NumberPieces(const std::vector<Part3d *> &parts, const std::set<std::string> *only,
                                     const std::vector<std::vector<BBox3>> *faceBoxes = nullptr);

            const Shape3d &Shape() const { return shape; }
            const std::string &Id() { return id.Get(); }
            void SetId(std::string s) {
                id.id = std::move(s);
                Changed();
            }
            uint32_t Count(Kind3d kind) const;
            const Properties &Props(Kind3d kind, uint32_t i) const;
            void SetProps(Kind3d kind, uint32_t i, Properties p);
            std::string IdAt(Kind3d kind, uint32_t i) const;
            void SetIdAt(Kind3d kind, uint32_t i, const std::string &given);
            void Number(const std::string &by);
            // the elements' order and properties kept: views taken before stay valid
            Part3d &Translate(const Vector3 &v) {
                shape.Translate(v);
                Changed();
                return *this;
            }
            Part3d &Move(const RigidMotion &g) {
                shape.Move(g);
                Changed();
                return *this;
            }
            Part3d &Rotate(const Axis &axis, double degrees) { return Move(RigidMotion::About(axis, degrees)); }
            Part3d &Mirror(const AxisSystem &plane) {
                shape.Mirror(plane);
                Changed();
                return *this;
            }
            Part3d &Scale(const Vector3 &p, double s, bool scaleMaxh, bool scaleMinh);
            Part3d Prefixed(const std::string &place) const;
            void Rename(const std::string &to);
            void RenameScope(const std::string &from, const std::string &to);

            // the elements of kind of the solid, face or edge i, in the order its faces' loops meet them
            std::vector<uint32_t> Within(Kind3d kind, Kind3d of, uint32_t i) const;
            // the faces at edge i, the edges at vertex i
            std::vector<uint32_t> Around(Kind3d of, uint32_t i) const;
            std::vector<uint32_t> OuterEdges(uint32_t face) const;
            std::vector<uint32_t> Propagated(Kind3d kind, const std::vector<uint32_t> &seeds, Continuity c, const std::vector<uint32_t> &among) const;

            std::string Kind() const;
            std::string KindAt(Kind3d kind, uint32_t i) const;
            // isSecond false: the mass and the centre only, the second moments not computed
            Moments3d MomentsAt(Kind3d kind, uint32_t i, bool isSecond = true) const;
            BBox3 BoxAt(Kind3d kind, uint32_t i) const;
            // the box pieces are ordered and picked by: a face's `Face3d::OrderBox`, a solid's its faces', an edge's least box,
            // a vertex's its point; the part's the union of its faces' (without faces its edges'). faceBoxes: the faces'
            // order boxes where already known (`FaceOrderBoxes`)
            std::vector<BBox3> FaceOrderBoxes() const;
            BBox3 OrderBoxAt(Kind3d kind, uint32_t i, const std::vector<BBox3> *faceBoxes = nullptr) const;
            BBox3 OrderBox(const std::vector<BBox3> *faceBoxes = nullptr) const;
            // the piece as the trim's rule reads it, nothing more: keep_left / keep_right the side, keep_largest /
            // keep_smallest the size (the volume, the area without solids), keep_closest_to / remove_closest_to its box's centre
            TrimPiece TrimPieceOf(const TrimRule3d &rule, int side, const std::vector<BBox3> *faceBoxes = nullptr) const;
            // the joined moments of its solids, else its faces, else its edges
            Moments3d Moments(bool isSecond) const;
            Measured3d Measure() const;
            Measured3d MeasureAt(Kind3d kind, uint32_t i) const;
            std::optional<Axis> PlaneAt(uint32_t face) const;
            // the face's normal out of the material at the point of it nearest p
            Vector3 OutwardNormal(uint32_t face, const Vector3 &p) const;
            // two faces across an edge, two edges at a vertex: they run on into each other
            bool Continues(Kind3d kind, uint32_t across, uint32_t from, uint32_t to, Continuity c) const;
            // the distance along the unit direction from origin to the first of the faces it meets farther than OCC's confusion
            std::optional<double> FirstHit(const Vector3 &origin, const Vector3 &direction, const std::vector<uint32_t> &faces) const;

            // the part's export to OCC where made (the OCC module's, of its own type), kept until the part changes (its shape,
            // its elements' properties or its id): a face's or an edge's export picks its element from it
            std::shared_ptr<const void> &ExportCache() const { return exported; }
            // raised by every change of the part: who read it before knows that it did
            size_t Changes() const { return changes; }

        private:
            Shape3d shape;
            mutable std::shared_ptr<const void> exported;
            size_t changes = 0;
            ObjectId id{"Shape"};
            std::string scope;

            void Changed() {
                exported.reset();
                ++changes;
            }
            void NumberPieces();
            template <bool isSecond>
            Moments3d SolidMoments(uint32_t i) const;
            double AcrossCurvature(uint32_t face, const Vector3 &p, const Vector3 &tangent) const;
    };

}
