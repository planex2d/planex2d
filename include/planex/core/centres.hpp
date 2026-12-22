// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <cstddef>
#include <span>
#include <utility>

#include "planex/core/vector3.hpp"

namespace planex2d {

    // by coordinate k, then each run of centres that follow each other within tol by the next coordinate
    template <class T>
    void SortByCentres(std::span<std::pair<Vector3, T>> pieces, int k, double tol) {
        const auto At = [k](const std::pair<Vector3, T> &p) { return k == 0 ? p.first.x : k == 1 ? p.first.y : p.first.z; };
        std::ranges::sort(pieces, {}, At);
        if (k == 2)
            return;
        size_t start = 0;
        for (size_t i = 1; i <= pieces.size(); ++i)
            if (i == pieces.size() || At(pieces[i]) - At(pieces[i - 1]) > tol) {
                SortByCentres(pieces.subspan(start, i - start), k + 1, tol);
                start = i;
            }
    }

}
