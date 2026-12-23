// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

// planex2d's own file, not netgen's: it stands in for ngcore's ngcore_api.hpp and utils.hpp with only what the SIMD
// headers beside it use, written after netgen's definitions (libsrc/core/ngcore_api.hpp, utils.hpp), so that those
// headers compile without the rest of ngcore
#ifndef PLANEX_NGCORE_SIMD_API_HPP
#define PLANEX_NGCORE_SIMD_API_HPP

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ostream>
#include <type_traits>

#ifndef NETGEN_INLINE
#if defined(__GNUC__)
#define NETGEN_INLINE __attribute__((__always_inline__)) inline
#elif defined(_MSC_VER)
#define NETGEN_INLINE __forceinline inline
#else
#define NETGEN_INLINE inline
#endif
#endif

#if (defined(__amd64__) || defined(_M_AMD64)) && !defined(NETGEN_ARCH_AMD64)
#define NETGEN_ARCH_AMD64
#endif

#if (defined(__aarch64__) || defined(_M_ARM64)) && !defined(NETGEN_ARCH_ARM64)
#define NETGEN_ARCH_ARM64
#endif

namespace ngcore {

    using std::memcpy;
    using std::ostream;

    template <int N>
    using IC = std::integral_constant<int, N>;

}

#endif
