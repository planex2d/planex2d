// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/core/parallel.hpp"

#ifdef PLANEX_THREADS
#include <charconv>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <taskflow/algorithm/for_each.hpp>
#include <taskflow/core/task_group.hpp>
#include <taskflow/taskflow.hpp>

#include "planex/core/config.hpp"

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

namespace planex2d {

    // f(of, k) for each k < n on planex's threads where it runs on them, else in order; inside one of their tasks too: its
    // thread runs the others' tasks while it waits. As in order: each task's warnings are held and passed on afterwards in
    // the order of k, up to the first k that raised, whose exception is raised again
    void ForEachOnThreadsOf(size_t n, void (*f)(void *, size_t), void *of) {
#ifdef PLANEX_THREADS
        if (n >= 2 && Executor().num_workers() >= 2) {
            std::vector<std::vector<std::string>> held(n);
            std::vector<std::exception_ptr> raised(n);
            const auto task = [&](size_t k) {
                std::vector<std::string> *const before = heldWarnings;
                heldWarnings = &held[k];
                try {
                    f(of, k);
                } catch (...) {
                    raised[k] = std::current_exception();
                }
                heldWarnings = before;
            };
            if (Executor().this_worker_id() < 0) {
                tf::Taskflow flow;
                flow.for_each_index(size_t{0}, n, size_t{1}, task);
                Executor().run(flow).get();
            } else {
                tf::TaskGroup group = Executor().task_group();
                for (size_t k = 0; k < n; ++k)
                    group.silent_async([&task, k] { task(k); });
                group.corun();
            }
            for (size_t k = 0; k < n; ++k) {
                for (const std::string &text : held[k])
                    Warning() << text;
                if (raised[k])
                    std::rethrow_exception(raised[k]);
            }
            return;
        }
#endif
        for (size_t k = 0; k < n; ++k)
            f(of, k);
    }

}
