// Threads for largest() (issue #7, spec/parallelisation_design.md): a parallel loop with
// dynamic scheduling, and the running best area shared between threads.
//
// Results never depend on the number of threads or on timing: callers store what each item
// finds under the item's index and combine the items in index order afterwards. Only the
// amount of pruning varies, because a thread may see the running best later than a serial
// run would; pruning removes only areas strictly below the running best, which is always the
// area of a rectangle already found, so it never removes the answer or an equal area.
#pragma once

#include "choi/algebraic.hpp"

#include <flint/flint.h>
#include <mpfr.h>

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

namespace choi {

// Whether FLINT and MPFR were built to be called from several threads (FLINT's threading
// guide: thread-local storage in both). If not, everything runs on one thread (review #12).
inline bool thread_safe_libraries() {
#if defined(FLINT_USES_TLS) && FLINT_USES_TLS
    return mpfr_buildopt_tls_p() != 0;
#else
    return false;
#endif
}

// The number of threads to use for `threads` (0: all hardware threads); 1 if the libraries
// are not thread-safe.
inline int resolve_threads(int threads) {
    if (!thread_safe_libraries()) return 1;
    if (threads > 0) return threads;
    const unsigned h = std::thread::hardware_concurrency();
    return h == 0 ? 1 : static_cast<int>(h);
}

// fn(i, worker) for i = 0, ..., n - 1, on up to `threads` threads (the caller is worker 0).
// Items are taken in increasing order by whichever worker is free. With one thread (or one
// item) it is a plain loop in order, on the calling thread. The first exception thrown by
// fn is rethrown after all workers stop; the remaining items are then skipped. If a thread
// cannot be started, the items run on the threads that were (at least the caller). Each
// worker frees FLINT's per-thread caches before it exits (flint_cleanup).
template <class Fn>
void parallel_for(size_t n, int threads, Fn&& fn) {
    if (!thread_safe_libraries()) threads = 1;
    const int t = static_cast<int>(std::min<size_t>(static_cast<size_t>(std::max(1, threads)), n));
    if (t <= 1) {
        for (size_t i = 0; i < n; ++i) fn(i, 0);
        return;
    }
    std::atomic<size_t> next{0};
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex error_mutex;
    auto work = [&](int w) {
        for (;;) {
            if (failed.load(std::memory_order_relaxed)) return;
            const size_t i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= n) return;
            try {
                fn(i, w);
            } catch (...) {
                const std::lock_guard<std::mutex> lock(error_mutex);
                if (!error) error = std::current_exception();
                failed = true;
            }
        }
    };
    std::vector<std::thread> pool;
    pool.reserve(static_cast<size_t>(t - 1));
    for (int w = 1; w < t; ++w) {
        try {
            pool.emplace_back([&work, w] {
                work(w);
                FieldValue::clear_thread_cache();
                flint_cleanup();
            });
        } catch (...) {  // out of threads: the ones started, and the caller, do the work
            break;
        }
    }
    work(0);
    for (auto& th : pool) th.join();
    if (error) std::rethrow_exception(error);
}

// The largest area found so far, shared between threads. offer() raises it; a thread keeps
// its own copy (refresh()) so that reading it costs no lock unless it changed.
class Incumbent {
   public:
    void offer(const RealRoot& area) {
        const std::lock_guard<std::mutex> lock(mutex_);
        if (best_ && !(area > *best_)) return;
        best_ = area;
        version_.fetch_add(1, std::memory_order_release);
    }
    // Updates `local` to the current best if it changed since `seen`. Returns whether a best
    // exists.
    bool refresh(std::optional<RealRoot>& local, unsigned& seen) const {
        const unsigned v = version_.load(std::memory_order_acquire);
        if (v != seen) {
            const std::lock_guard<std::mutex> lock(mutex_);
            local = best_;
            seen = version_.load(std::memory_order_relaxed);
        }
        return local.has_value();
    }

   private:
    mutable std::mutex mutex_;
    std::optional<RealRoot> best_;
    std::atomic<unsigned> version_{0};
};

}  // namespace choi
