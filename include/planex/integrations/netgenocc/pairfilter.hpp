// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <memory>

#include <BOPAlgo_PaveFiller.hxx>
#include <TopTools_DataMapOfShapeInteger.hxx>
#include <TopTools_ListOfShape.hxx>

#include "planex/core/config.hpp"
#include "planex/integrations/netgenocc/planarfaces.hpp"

namespace planex2d {

    // planeOf: the faces on the planes the pre-split split, each with its plane's number
    std::unique_ptr<BOPAlgo_PaveFiller> IntersectedWithoutEdgeContacts(const TopTools_ListOfShape &arguments, const TopTools_ListOfShape &tools,
                                                                       const TopTools_DataMapOfShapeInteger &planeOf, bool parallel);

    // op reads the intersections OCC keeps in intersections: declared after them, it is destroyed first
    template <class Op>
    struct OCCOperation {
        std::unique_ptr<BOPAlgo_PaveFiller> intersections;
        std::unique_ptr<Op> op;

        static OCCOperation Of(const TopTools_ListOfShape &arguments, const TopTools_ListOfShape &tools, const TopTools_DataMapOfShapeInteger &planeOf,
                               bool parallel) {
            if (IsPlanarFacesTrial())
                return {nullptr, std::make_unique<WithPlanarFaces<Op>>()};
            if (!config::state->occ_fuse_skip_edge_contacts)
                return {nullptr, std::make_unique<Op>()};
            OCCOperation out{IntersectedWithoutEdgeContacts(arguments, tools, planeOf, parallel), nullptr};
            out.op = std::make_unique<Op>(*out.intersections);
            return out;
        }
    };

}
