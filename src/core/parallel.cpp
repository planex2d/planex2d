// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/core/parallel.hpp"

#ifdef PLANEX_THREADS
#include <charconv>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <thread>

#include <taskflow/taskflow.hpp>

namespace planex2d {

    namespace {

        // PLANEX_NUM_THREADS, read once: a Taskflow pool keeps its workers. Without it one per hardware thread, which counts
        // each core twice where it runs two threads (the server's 6 cores as 12: each spline fit took about twice as long)
        size_t WorkersAsked() {
            const char *asked = std::getenv("PLANEX_NUM_THREADS");
            if (!asked)
                return std::thread::hardware_concurrency();
            size_t n = 0;
            const char *end = asked + std::strlen(asked);
            const auto [at, error] = std::from_chars(asked, end, n);
            if (error != std::errc() || at != end || n == 0)
                throw std::invalid_argument("PLANEX_NUM_THREADS: a whole number of threads above 0, not '" + std::string(asked) + "'");
            return n;
        }

    }

    tf::Executor &OwnExecutor() {
        static tf::Executor executor(WorkersAsked());
        return executor;
    }

}
#endif
