// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <new>

namespace planex2d {

    // a std::vector's memory on 64 bytes (a cache line, one AVX-512 register)
    template <class T>
    struct AlignedAllocator {
        using value_type = T;
        static constexpr std::align_val_t alignment{64};

        AlignedAllocator() = default;
        template <class U>
        AlignedAllocator(const AlignedAllocator<U> &) {}
        T *allocate(size_t n) { return static_cast<T *>(::operator new(n * sizeof(T), alignment)); }
        void deallocate(T *p, size_t) { ::operator delete(p, alignment); }
        bool operator==(const AlignedAllocator &) const { return true; }
    };

}
