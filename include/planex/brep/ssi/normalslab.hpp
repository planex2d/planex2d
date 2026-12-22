// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/brep/bsplinemap.hpp"

namespace planex2d::ssi {

    // F(x, w) = S(x) + w n(x) proven one to one on the surface's whole (U, V) times |w| <= reach: its normals' segments of
    // that length meet nowhere but where they start. False: not proven within the budget; a rational, closed or unclamped
    // surface is not proven yet
    bool IsSlabEmbedded(const BSplineMap &m, double reach);

}
