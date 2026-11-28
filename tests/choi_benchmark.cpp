// Benchmark: the largest rectangle of each polygon in a rings file, timed per type, through the
// library's own entry point (largest_rectangles_by_type with its timing hook). Not part of
// the suite; driven by tools/benchmark.py.
//
//   choi_benchmark <rings file> [repeats, default 1] [threads]
//
// With `threads` (0: all hardware threads), only the pruned largest(P, stats, threads) is
// timed instead, one row per polygon with part "largest" (spec/03 3.22).
//
// Input: "POLYGON <name>" then "RING x0 y0 x1 y1 ..." (as tools/compare_projectmir_results.py
// writes). Output, CSV on stdout, one row per polygon and timed part:
//   case,n,reflex,part,seconds,area,x0,y0,x1,y1,x2,y2,x3,y3,type
// part is a type (its largest rectangle, if any), "setup" (shared preprocessing) or "total"
// (the whole call, with the largest rectangle overall). With repeats > 1 every time is the
// minimum over the repeats (the results are the same each time). A polygon the library
// rejects gets one row with part "error" and the message in place of the area.
#include "choi/largest.hpp"

#include <chrono>
#include <cstdio>
#include <iostream>
#include <optional>

static void row(const std::string& name, int n, int k, const std::string& part, double secs, const choi::Rectangle* r) {
    std::printf("%s,%d,%d,%s,%.6f", name.c_str(), n, k, part.c_str(), secs);
    if (r) {
        std::printf(",%.17g", r->area.approx());
        for (const auto& [x, y] : r->corners) std::printf(",%.17g,%.17g", x.approx(), y.approx());
        std::printf(",%s", r->type.c_str());
    } else {
        std::printf(",,,,,,,,,,");
    }
    std::printf("\n");
    std::fflush(stdout);
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: choi_benchmark <rings file> [repeats]\n";
        return 2;
    }
    const int repeats = argc > 2 ? std::max(1, std::atoi(argv[2])) : 1;
    const bool pruned = argc > 3;
    const int threads = pruned ? std::atoi(argv[3]) : 1;
    std::FILE* f = std::fopen(argv[1], "r");
    if (!f) return 2;
    std::printf("case,n,reflex,part,seconds,area,x0,y0,x1,y1,x2,y2,x3,y3,type\n");
    static char buf[1 << 20];
    std::string name;
    while (std::fgets(buf, sizeof buf, f)) {
        const std::string line(buf);
        if (line.rfind("POLYGON ", 0) == 0) {
            name = line.substr(8);
            while (!name.empty() && (name.back() == '\n' || name.back() == '\r')) name.pop_back();
        } else if (line.rfind("RING", 0) == 0) {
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
                if (pruned) {
                    double best = 0;
                    std::optional<choi::Rectangle> r;
                    for (int rep = 0; rep < repeats; ++rep) {
                        const auto t0 = std::chrono::steady_clock::now();
                        r = choi::largest(P, nullptr, threads);
                        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                        if (rep == 0 || s < best) best = s;
                    }
                    row(name, P.size(), k, "largest", best, r ? &*r : nullptr);
                    continue;
                }
                std::map<std::string, double> best_secs;
                double best_total = 0;
                std::map<std::string, choi::Rectangle> result;
                for (int rep = 0; rep < repeats; ++rep) {
                    std::map<std::string, double> secs;
                    const auto t0 = std::chrono::steady_clock::now();
                    result = choi::largest_rectangles_by_type(P, &secs);
                    const double total = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    if (rep == 0 || total < best_total) best_total = total;
                    for (const auto& [part, s] : secs)
                        if (rep == 0 || s < best_secs[part]) best_secs[part] = s;
                }
                for (const auto& [part, s] : best_secs) {
                    const auto it = result.find(part);
                    row(name, P.size(), k, part, s, it == result.end() ? nullptr : &it->second);
                }
                const choi::Rectangle* overall = nullptr;
                for (const auto& [type, r] : result)
                    if (!overall || r.area > overall->area) overall = &r;
                row(name, P.size(), k, "total", best_total, overall);
            } catch (const std::exception& e) {
                std::string msg = e.what();
                for (char& c : msg)
                    if (c == ',' || c == '\n') c = ' ';
                std::printf("%s,%zu,,error,,%s,,,,,,,,,\n", name.c_str(), pts.size(), msg.c_str());
                std::fflush(stdout);
            }
        }
    }
    std::fclose(f);
    return 0;
}
