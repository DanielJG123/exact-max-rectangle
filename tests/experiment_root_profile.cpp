// Experiment (issue #165): where root finding and exact algebraic arithmetic spend their time.
// Built with CHOI_ROOT_PROFILE (include/choi/root_profile.hpp); not part of the suite.
//
//   experiment_root_profile [--stream] <rings file> [case ...]
//
// For each polygon (or only the named cases), with cold root memos and field caches:
// - mode "pruned": the pruned solver largest(P) on one thread, as users call it;
// - mode "full": the per-type solvers in the order of largest_rectangles_by_type_all, each
//   timed with its own counters. The memos are shared across types, as in the library, so a
//   later type can reuse roots that an earlier one found.
//
// --stream: full mode only, type F last, and one set of rows per (type, pass, top vertex) as
// soon as it finishes (mode "stream", part e.g. "B3@p0u7"), so a run stopped by a time limit
// still shows where its time went.
//
// Output, CSV: case,n,reflex,mode,part,part_seconds,counter,count,counter_seconds
// One row per (part, counter) with a nonzero count, plus a row with counter "total" per part.
// Counter times are inclusive (a nested scope counts in both); see root_profile.hpp.
#include "choi/largest.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
namespace rp = choi::rootprof;

struct Snapshot {
    std::array<long long, rp::NumCounters> count{}, ns{};
};
Snapshot take() {
    Snapshot s;
    for (std::size_t i = 0; i < rp::NumCounters; ++i) {
        s.count[i] = rp::stats().count[i].load();
        s.ns[i] = rp::stats().ns[i].load();
    }
    return s;
}

void cold() {
    choi::RealRoot::clear_memos_for_profiling();
    choi::FieldValue::clear_thread_cache();
    rp::reset();
}

void emit(const std::string& name, int n, int k, const char* mode, const std::string& part, double seconds,
          const Snapshot& a, const Snapshot& b) {
    std::printf("%s,%d,%d,%s,%s,%.6f,total,,\n", name.c_str(), n, k, mode, part.c_str(), seconds);
    for (std::size_t i = 0; i < rp::NumCounters; ++i) {
        const long long c = b.count[i] - a.count[i];
        if (c == 0) continue;
        std::printf("%s,%d,%d,%s,%s,%.6f,%s,%lld,%.6f\n", name.c_str(), n, k, mode, part.c_str(), seconds,
                    rp::name(static_cast<rp::Counter>(i)), c, (b.ns[i] - a.ns[i]) * 1e-9);
    }
    std::fflush(stdout);
}

// The per-type solvers, timed and counted one type at a time (as largest_rectangles_by_type_all).
bool stream = false;

void full_mode(const std::string& name, const prs::SimplePolygon& P, int k) {
    using namespace choi;
    cold();
    std::string where;  // the pass and top vertex of the current call, in stream mode
    const bool has_collinear = collinear_triple(P).has_value();
    std::map<std::string, double> secs;
    std::map<std::string, std::array<long long, rp::NumCounters>> cnt, ns;
    auto run = [&](const std::string& type, auto&& body) {
        const Snapshot a = take();
        const auto t0 = Clock::now();
        body();
        const double dt = std::chrono::duration<double>(Clock::now() - t0).count();
        secs[type] += dt;
        const Snapshot b = take();
        if (stream) emit(name, P.size(), k, "stream", type + where, dt, a, b);
        auto& c = cnt[type];
        auto& t = ns[type];
        for (std::size_t i = 0; i < rp::NumCounters; ++i) {
            c[i] += b.count[i] - a.count[i];
            t[i] += b.ns[i] - a.ns[i];
        }
    };
    prs::Options opt;
    opt.check_simple = false;
    std::optional<prs::RayShooter> R;
    run("setup", [&] { R.emplace(P.vertices(), opt); });
    run("A", [&] { (void)type_a(*R); });
    auto run_f = [&] {
        where.clear();
        run("F", [&] {
            TypeF f(*R, has_collinear);
            (void)f.run();
        });
    };
    if (!stream) run_f();
    if (!P.strictly_convex()) {
        std::optional<Mirror> Mi;
        run("setup", [&] { Mi.emplace(P); });
        for (const prs::SimplePolygon* Q : {&P, &Mi->polygon()}) {
            const bool mirror = Q != &P;
            std::optional<EventMap> M;
            run("setup", [&] { M.emplace(*Q, 1, has_collinear, mirror ? nullptr : &*R); });
            for (int u = 0; u < Q->size(); ++u) {
                if (!Q->is_reflex(u) || !DoubleStaircase::tangent_range(*Q, u)) continue;
                where = "@p" + std::to_string(mirror ? 1 : 0) + "u" + std::to_string(u);
                if (!mirror) {
                    run("B1", [&] { (void)TypeB1(*M, u).maxima(); });
                    run("D", [&] { (void)TypeD(*M, u).maxima(); });
                    run("E", [&] { (void)TypeE(*M, u).maxima(); });
                }
                run("B2", [&] { (void)TypeB2(*M, u).maxima(); });
                run("B3", [&] { (void)TypeB3(*M, u).maxima(); });
                run("C", [&] { (void)TypeC(*M, u).maxima(); });
            }
            where.clear();
        }
    }
    if (stream) run_f();
    for (const auto& [type, s] : secs) {
        Snapshot a, b;
        for (std::size_t i = 0; i < rp::NumCounters; ++i) {
            b.count[i] = cnt[type][i];
            b.ns[i] = ns[type][i];
        }
        emit(name, P.size(), k, "full", type, s, a, b);
    }
}

void pruned_mode(const std::string& name, const prs::SimplePolygon& P, int k) {
    cold();
    const Snapshot a = take();
    const auto t0 = Clock::now();
    (void)choi::largest(P, nullptr, 1);
    const double s = std::chrono::duration<double>(Clock::now() - t0).count();
    emit(name, P.size(), k, "pruned", "largest", s, a, take());
}

}  // namespace

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--stream") {
        stream = true;
        ++argv;
        --argc;
    }
    if (argc < 2) {
        std::fprintf(stderr, "usage: experiment_root_profile [--stream] <rings file> [case ...]\n");
        return 2;
    }
    const std::set<std::string> only(argv + 2, argv + argc);
    std::FILE* f = std::fopen(argv[1], "r");
    if (!f) return 2;
    std::printf("case,n,reflex,mode,part,part_seconds,counter,count,counter_seconds\n");
    static char buf[1 << 20];
    std::string name;
    while (std::fgets(buf, sizeof buf, f)) {
        const std::string line(buf);
        if (line.rfind("POLYGON ", 0) == 0) {
            name = line.substr(8);
            while (!name.empty() && (name.back() == '\n' || name.back() == '\r')) name.pop_back();
            continue;
        }
        if (line.rfind("RING", 0) != 0 || (!only.empty() && !only.count(name))) continue;
        std::vector<prs::Point> pts;
        const char* p = buf + 4;
        char* end;
        for (;;) {
            const double x = std::strtod(p, &end);
            if (end == p) break;
            p = end;
            const double y = std::strtod(p, &end);
            p = end;
            pts.emplace_back(prs::exact(x), prs::exact(y));
        }
        try {
            const prs::SimplePolygon P(pts);
            int k = 0;
            for (int i = 0; i < P.size(); ++i) k += P.is_reflex(i);
            if (!stream) pruned_mode(name, P, k);
            full_mode(name, P, k);
        } catch (const std::exception& e) {
            std::fprintf(stderr, "%s: %s\n", name.c_str(), e.what());
        }
    }
    std::fclose(f);
    return 0;
}
