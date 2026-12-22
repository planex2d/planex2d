// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <compare>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/mitrecorner.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/edge.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    // a profile of any curves, square to the spine's start, swept along a spine of lines and arcs in one plane with sharp
    // corners: per profile edge and spine piece one face on its own surface, the faces of the two pieces at a corner sharing
    // the edge where their rails meet (`MitreCorner`); beside an arc the outer side goes straight on from its end
    class MitredSweep {
        private:
            // the profile's edges cut where the spine runs through them, so each lies on one side: its ends and side, by the
            // points' offset (to the left of the spine) and height (along the spine's plane's normal)
            struct Side {
                Edge edge;
                size_t from, to;
                double offset;
                // the profile's edge it is a part of, and its number
                Edge whole;
                size_t of;
            };
            struct Corner {
                double offset, height;
            };
            struct Piece {
                Edge edge;
                // the spine's plane's points and unit tangents at its ends; an arc's centre
                std::array<Vertex, 2> at, tangent;
                std::optional<Vertex> center;
                bool isCcw = true;
                double sweep = 0.0;
            };
            // the places a side's faces end at: the start and the end of the sweep, a smooth joint or an arc's own end (Station:
            // the profile as it stands there), a corner's bisector, a corner's inner rails
            enum class Kind { Station, Bisector, Rails };
            struct Place {
                Kind kind;
                // a station: before the joint (0, the end of piece `joint` - 1) or after it (1); joint k lies before piece k
                size_t joint;
                int after = 0;
                auto operator<=>(const Place &) const = default;
            };
            // a face along the spine: on piece `piece`, or straight on beyond its start (-1) or its end (1)
            struct Stretch {
                size_t piece;
                int beyond = 0;
                Place from, to;
            };

            const WireList &loops;
            AxisSystem plane, profile;
            std::string call;
            bool isSolid;
            std::vector<Piece> pieces;
            std::vector<std::optional<MitreCorner>> corners;
            std::vector<Corner> points;
            std::vector<Side> sides;
            Shape3dBuilder builder;
            std::map<std::pair<size_t, Place>, uint32_t> vertices;
            std::map<std::pair<size_t, Place>, uint32_t> crossEdges;
            std::map<std::array<size_t, 3>, uint32_t> rails;
            uint32_t faces = 0;
            // the faces of one profile edge along one piece, cut only where the spine runs through the profile
            std::map<std::array<size_t, 3>, std::vector<uint32_t>> parts;
            // the profile's loop about the spine: 1 counterclockwise, -1 clockwise
            double turnSense = 1.0;
            Shell3d shell;

            void SplitProfile(const Wire &wire);
            std::vector<Stretch> StretchesOf(const Side &s) const;
            Vertex FlatAt(const Place &p, double offset) const;
            Vector3 PointAt(const Place &p, const Corner &c) const { return plane.ToXYZ(FlatAt(p, c.offset)) + plane.Normal() * c.height; }
            uint32_t VertexOf(size_t point, const Place &p);
            // the profile's own edge as it stands at a joint
            AxisSystem StandingAt(const Place &p) const;
            SurfaceMap MapOf(const Side &s, const Stretch &x) const;
            Edge RailPicture(const SurfaceMap &map, const Stretch &x, const Vertex &a, const Vertex &b, const Vector3 &next) const;
            Edge CrossPicture(const SurfaceMap &map, const Side &s, const Place &p, const Vertex &a, const Vertex &b) const;
            void AddSide(size_t side);
            void AddCap(bool isEnd);

        public:
            // loops: the outline and its holes on the profile's plane, or one open wire
            MitredSweep(const WireList &loops, const AxisSystem &profile, const Wire &spine, bool isSolid, const std::string &call);
            Shape3d Made(const Properties &props) &&;
    };

}
