// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>

// ngcore's SIMD classes under a name of planex2d's own, as in septicpieces.cpp: included in sources only and never beside
// netgen's own headers (the two share their include guards); a header naming the width repeats ngcore's rule
#define ngcore planex2d_simd
#define ngbla planex2d_simd_bla
#include "simd.hpp"
#undef ngbla
#undef ngcore

namespace planex2d {

    // twice the native width: 8 under AVX2, 16 under AVX-512, 4 on NEON
    using Lanes = planex2d_simd::MultiSIMD<2, double>;
    inline constexpr size_t lanes = Lanes::Size();

    // ngcore's FMA is fused only at a native width (its generic one is c + a * b): a wider one fused on each half
    template <int N>
    planex2d_simd::SIMD<double, N> FMA(planex2d_simd::SIMD<double, N> a, planex2d_simd::SIMD<double, N> b, planex2d_simd::SIMD<double, N> c) {
        if constexpr (planex2d_simd::IsNativeSIMDSize(N))
            return planex2d_simd::FMA(a, b, c);
        else
            return planex2d_simd::SIMD<double, N>(FMA(a.Lo(), b.Lo(), c.Lo()), FMA(a.Hi(), b.Hi(), c.Hi()));
    }

}
