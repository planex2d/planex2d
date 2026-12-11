// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>

#include <Message_ProgressRange.hxx>

namespace planex2d {

    // a trial: with PLANEX_PLANAR_FACES=1 in the environment px3's Booleans, Glue, Split, Trim and Pocket build their planar faces
    // in planex, on OCC's intersections of every face pair
    bool IsPlanarFacesTrial();

    struct PlanarFacesCounts {
        size_t asOCC = 0;
        size_t otherThanOCC = 0;
        size_t leftToOCC = 0;
        double intersectSeconds = 0.0;
        double occFacesSeconds = 0.0;
        double planexFacesSeconds = 0.0;
        double buildSeconds = 0.0;
    };
    PlanarFacesCounts &PlanarFacesCounted();

    template <class Op>
    class WithPlanarFaces : public Op {
        public:
            void Build(const Message_ProgressRange &range = Message_ProgressRange()) override;
    };

}
