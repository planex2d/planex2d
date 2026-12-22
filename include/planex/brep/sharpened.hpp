// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // pictures: per face, each running along the edge of s it pictures; points: per vertex of s; owners: per vertex the
    // face whose picture's end its point is (none: the number of faces)
    struct MovedFaces {
        std::vector<SurfaceMap> maps;
        std::vector<std::vector<Shape3dBuilder::Picture>> pictures;
        std::vector<Vector3> points;
        std::vector<uint32_t> owners;
    };

    std::optional<Edge> ReEnded(const Edge &picture, const Vertex &from, const Vertex &to);

    // points: per vertex a point near it; names: per edge as messages name it
    struct Topology {
        std::vector<std::array<uint32_t, 2>> ends;
        std::vector<std::vector<uint32_t>> faces;
        std::vector<Vector3> points;
        std::vector<std::string> names;
    };

    Topology TopologyOf(const Shape3d &s);

    // key (vertex, face, edge): where that face's copy of the edge ends at a corner of round and sharp edges
    using CornerEnds = std::map<std::array<uint32_t, 3>, Vector3>;

    // call: the name its messages start with
    void Sharpened(const Topology &t, const std::vector<bool> &isSharp, MovedFaces &m, const CornerEnds &ends, const std::string &call);

}
