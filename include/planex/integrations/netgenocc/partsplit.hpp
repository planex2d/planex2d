// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <vector>

#include <TopoDS_Shape.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>

#include "planex/shape/split.hpp"

namespace planex2d {

    struct PartRule {
        TrimRule::Kind kind;
        gp_Pnt point;
    };

    TopoDS_Shape PlaneCutter(const gp_Pln &plane, const TopoDS_Shape &part);
    std::vector<TopoDS_Shape> SplitPieces(const TopoDS_Shape &part, const TopoDS_Shape &cutter);
    TopoDS_Shape TrimmedPart(const TopoDS_Shape &part, const TopoDS_Shape &cutter, const PartRule &rule);
    TopoDS_Shape Imprinted(const TopoDS_Shape &part, const TopoDS_Shape &curves);

}
