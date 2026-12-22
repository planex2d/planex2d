// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>

namespace planex2d::ssi {

    // up to two nodes a and b of a polynomial's variable x: s = x - a, r = x - b, h = b - a
    struct NewtonNodes {
        size_t count = 0;
        double s = 0.0, r = 0.0, h = 0.0;
    };

    // a polynomial's value at x in Newton's form at the nodes, c[0] + s c[1] + s r c[2] (as many terms as nodes and one more), kept so through
    // sums and products: of one known to be 0 at the nodes the last coefficient is its value divided by s, or by s r, no two near
    // values subtracted
    template <class S>
    struct NewtonForm {
        NewtonNodes nodes;
        std::array<S, 3> c{};

        const S &Divided() const { return c[nodes.count]; }

        NewtonForm operator+(const NewtonForm &o) const {
            NewtonForm out{nodes, c};
            for (size_t k = 0; k <= nodes.count; ++k)
                out.c[k] = out.c[k] + o.c[k];
            return out;
        }
        NewtonForm operator*(double f) const {
            NewtonForm out{nodes, c};
            for (size_t k = 0; k <= nodes.count; ++k)
                out.c[k] = out.c[k] * f;
            return out;
        }
        // s s = s r + h s
        NewtonForm operator*(const NewtonForm &o) const {
            NewtonForm out{nodes, {}};
            out.c[0] = c[0] * o.c[0];
            if (nodes.count == 1)
                out.c[1] = c[0] * o.c[1] + c[1] * o.c[0] + c[1] * o.c[1] * nodes.s;
            if (nodes.count == 2) {
                out.c[1] = c[0] * o.c[1] + c[1] * o.c[0] + c[1] * o.c[1] * nodes.h;
                out.c[2] = c[0] * o.c[2] + c[2] * o.c[0] + c[1] * o.c[1] + (c[1] * o.c[2] + c[2] * o.c[1]) * nodes.s + c[2] * o.c[2] * (nodes.s * nodes.r);
            }
            return out;
        }
    };

}
