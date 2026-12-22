// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <vector>

#include <TopoDS_Compound.hxx>
#include <TopoDS_Shape.hxx>

#include "planex/boolean/boolean.hpp"

namespace planex2d {

    struct Imprints {
        TopoDS_Compound edges;
        TopoDS_Shape a, b;
    };

    std::optional<TopoDS_Compound> FlattenedCuts(const TopoDS_Shape &a, const TopoDS_Shape &b, size_t cells);
    std::optional<Imprints> FlattenedImprints(const TopoDS_Shape &a, const TopoDS_Shape &b, size_t cells);
    std::optional<TopoDS_Shape> FlattenedBoolean(const TopoDS_Shape &a, const TopoDS_Shape &b, BooleanOp op, size_t cells);
    // the probes' measure: each Boolean (a, b, op) on a thread of its own at once, its own steps in order on that thread
    struct FlattenedCall {
        TopoDS_Shape a, b;
        BooleanOp op;
    };
    std::vector<std::optional<TopoDS_Shape>> FlattenedBooleans(const std::vector<FlattenedCall> &calls, size_t cells);

}
