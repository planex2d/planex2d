// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include <TopoDS_Shape.hxx>

#include "planex/boolean/boolean.hpp"

namespace planex2d {

    bool &SlabBooleans();
    bool &SlabCheckFull();

    struct SlabCounts {
        size_t built = 0;
        size_t leftToOCC = 0;
        std::string why;
        double readSeconds = 0.0;
        double projectSeconds = 0.0;
        double cleanSeconds = 0.0;
        double sectionsSeconds = 0.0;
        size_t local = 0;
        std::string localWhy;
        double localSeconds = 0.0;
        double combineSeconds = 0.0;
        double stackSeconds = 0.0;
        double solidsSeconds = 0.0;
        double mergeSeconds = 0.0;
        double checkSeconds = 0.0;
    };
    SlabCounts &SlabCounted();

    std::optional<TopoDS_Shape> SlabBoolean(const std::vector<TopoDS_Shape> &parts, BooleanOp op);

}
