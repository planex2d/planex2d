// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>

#include <BRepCheck_Analyzer.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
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

    inline ShapeCheck CheckShape(const TopoDS_Shape &shape) {
        TopTools_IndexedDataMapOfShapeListOfShape faces;
        TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, faces);
        size_t free = 0;
        for (int i = 1; i <= faces.Extent(); ++i)
            if (faces(i).Extent() < 2)
                ++free;
        return {BRepCheck_Analyzer(shape).IsValid() == Standard_True, IsEachShellClosed(shape), free};
    }

}
