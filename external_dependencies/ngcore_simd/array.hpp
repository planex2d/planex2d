// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

// planex2d's own file, not netgen's: it stands in for ngcore's array.hpp with the one thing the SIMD headers beside it
// use, the range of indices 0 .. n - 1
#ifndef PLANEX_NGCORE_SIMD_ARRAY_HPP
#define PLANEX_NGCORE_SIMD_ARRAY_HPP

#include <cstddef>

namespace ngcore {

    class IntRange {
        private:
            size_t count;

        public:
            class Iterator {
                private:
                    size_t i;

                public:
                    constexpr explicit Iterator(size_t i) : i(i) {}
                    constexpr size_t operator*() const { return i; }
                    constexpr Iterator &operator++() {
                        ++i;
                        return *this;
                    }
                    constexpr bool operator!=(const Iterator &o) const { return i != o.i; }
            };

            constexpr explicit IntRange(size_t n) : count(n) {}
            constexpr Iterator begin() const { return Iterator(0); }
            constexpr Iterator end() const { return Iterator(count); }
    };

}

#endif
