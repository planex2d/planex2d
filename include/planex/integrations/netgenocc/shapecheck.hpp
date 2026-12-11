// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>

#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS_Shape.hxx>

namespace planex2d {

    struct ShapeCheck {
        bool valid;
        bool closed;
        size_t freeEdges;
    };

    // OCC's IsClosed counts a shell's edge uses, but of a solid or a compound it reads the shape's own flag, which OCC's
    // builders leave unset: each shell is asked
    inline bool IsEachShellClosed(const TopoDS_Shape &shape) {
        TopExp_Explorer shell(shape, TopAbs_SHELL);
        if (!shell.More())
            return BRep_Tool::IsClosed(shape);
        for (; shell.More(); shell.Next())
            if (!BRep_Tool::IsClosed(shell.Current()))
                return false;
        return true;
    }

    ShapeCheck CheckShape(const TopoDS_Shape &shape);

}
