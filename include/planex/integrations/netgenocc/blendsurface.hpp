// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <optional>
#include <string>
#include <vector>

#include <GeomAbs_Shape.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>

#include "planex/integrations/netgenocc/multisections.hpp"

namespace planex2d {

    // tensions: (fraction along the curve from its own start, tension) pairs, sorted; borders: at its own start, end
    struct BlendSide {
        TopoDS_Wire curve;
        std::vector<TopoDS_Face> supports;
        GeomAbs_Shape order = GeomAbs_C0;
        std::vector<gp_Pnt2d> tensions{{0.0, 1.0}, {1.0, 1.0}};
        bool trim = false;
        std::array<bool, 2> borders{true, true};
        std::optional<gp_Pnt> start;
        std::optional<bool> reverse;
    };

    struct BlendCall {
        std::string call;
        std::array<BlendSide, 2> sides;
        Coupling coupling = Coupling::Auto;
        std::optional<double> tol;
    };

    TopoDS_Shape BlendSurface(const BlendCall &c);

}
