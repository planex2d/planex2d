// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    // a fillet's G2 cross-section at one ball centre: the quintic from the contact on the ball's first face to the contact
    // on its second, in the plane across the centre line, meeting each face with its normal curvature there
    class G2Section {
        public:
            G2Section(const ssi::RollingBall &ball, const Vector3 &centre, const Vector3 &across);
            const std::array<Vector3, 6> &Poles() const { return poles; }
            // the section carried along `along` (the plane's normal) from `from` to `to`: V across from 0 to 1
            BSplineMap Extruded(const Vector3 &along, double from, double to) const;
            // the section turned about the frame's axis, from the frame's x direction; radial: the unit direction from the
            // axis to the section's centre, which lies at the angle 0 (radial the x direction) or pi (it opposite)
            BSplineMap Revolved(const AxisSystem &frame, const Vector3 &radial) const;

        private:
            std::array<Vector3, 6> poles;
    };

    // the curvature vector of the trace of the face's normal section along the unit direction t, at p (a point of the face)
    Vector3 NormalCurvatureVector(const SurfaceMap &face, const Vector3 &p, const Vector3 &t);

}
