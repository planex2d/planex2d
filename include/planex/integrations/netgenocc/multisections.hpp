// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <vector>

#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pnt.hxx>

namespace planex2d {

    // Auto lets OCC match the sections: vertex to vertex where they have as many, else by length
    enum class Coupling { Auto, Ratio, Vertices };

    struct MultiSectionsCall {
        std::vector<TopoDS_Shape> sections;
        std::vector<std::optional<gp_Pnt>> starts;
        std::vector<bool> reversed;
        bool ruled = false;
        Coupling coupling = Coupling::Auto;
        std::optional<TopoDS_Wire> spine;
        std::vector<TopoDS_Wire> guides;
    };

    TopoDS_Shape MultiSectionsShape(const MultiSectionsCall &c);

}
