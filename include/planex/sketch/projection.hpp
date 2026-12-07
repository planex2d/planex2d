// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>
#include <vector>

#include "planex/core/vertex.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    // a point of a projection: an edge seen end-on, or a vertex on its own
    struct ProjectedPoint {
        Vertex p;
        std::string name;
        std::optional<std::string> id;
    };
    // ids empty: all of the owner
    struct ProjectionSource {
        std::string owner;
        std::vector<std::string> ids;
    };
    struct Projection {
        Wire wire;
        std::vector<ProjectedPoint> points;
        std::optional<ProjectionSource> source = std::nullopt;
    };

}
