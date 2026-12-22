// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "planex/brep/ssi/rollingball.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d::ssi {

    // where a rolling-ball face's cut with another face ends: on the ball's contact line with its first face, with its
    // second, or on a further surface (the other face's border with a neighbour)
    enum class BallCutEnd { OnFirst, OnSecond, OnSurface };

    struct BallCutEvents {
        struct Event {
            Vector3 point, centre;
        };
        std::vector<Event> events, unsettled;
        size_t boxes = 0;
        bool isComplete = true;
        // boxes dropped by each of the six equations' ranges, dropped by the search's test, and halved
        std::vector<size_t> emptyBy;
        size_t excluded = 0, halved = 0;
    };

    BallCutEvents BallCutEventsOf(const RollingBall &ball, const SurfaceMap &other, BallCutEnd end, const SurfaceMap &border, const Vector3 &lo,
                                  const Vector3 &hi, size_t budget);

    struct ContactEnds {
        std::vector<Vector3> points;
        size_t boxes = 0;
        bool isComplete = true;
    };

    ContactEnds ContactLineEnds(const RollingBall &ball, bool isFirst, const SurfaceMap &ending, const Vector3 &lo, const Vector3 &hi, size_t budget);

    std::vector<BallCutEvents::Event> BallCutBetween(const RollingBall &ball, const SurfaceMap &other, const BallCutEvents::Event &from,
                                                     const BallCutEvents::Event &to, double step);

}
