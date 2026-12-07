// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>
#include <vector>

#include <TopoDS_Shape.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include "planex/integrations/netgenocc/prism.hpp"

namespace planex2d {

    struct HoleAt {
        gp_Pnt center;
        double d;
    };

    struct Counterbore {
        double d, depth;
    };

    // angles in radians, the cone's full opening
    struct Countersink {
        double d, angle;
    };

    struct HoleCall {
        gp_Dir dir;
        std::optional<double> length;
        PrismEnd until;
        double offset = 0.0;
        std::optional<double> pointAngle;
        std::optional<Counterbore> counterbore;
        std::optional<Countersink> countersink;
    };

    TopoDS_Shape HoleSolid(const TopoDS_Shape &target, const std::vector<HoleAt> &holes, const HoleCall &c, const std::string &scope);

}
