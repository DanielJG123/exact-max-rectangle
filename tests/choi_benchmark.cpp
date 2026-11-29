// Benchmark: the largest rectangle of each polygon in a rings file, timed per type, through the
// library's own entry point (largest_rectangles_by_type with its timing hook). Not part of
// the suite; driven by tools/benchmark.py.
//
//   choi_benchmark <rings file> [repeats, default 1] [threads]
//   choi_benchmark --check <case file>
//
// With `threads` (0: all hardware threads), only the pruned largest(P, stats, threads) is
// timed instead, one row per polygon with part "largest" (spec/03 3.22).
//
// With `--check`, runs both the full per-type solver (largest_rectangles_by_type_all) and the
// pruned single-thread solver (largest_all), compares their exact algebraic optima and any
// exact rational ORACLE_AREA / ORACLE_TYPE / ORACLE_CORNERS directives in the case file, and
// emits one CSV row per polygon with both exact check outcomes and %.17g display coordinates.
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
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

static std::string sanitize_csv(std::string s) {
    for (char& c : s)
        if (c == ',' || c == '\n' || c == '\r') c = ' ';
    return s;
}

static choi::Rational parse_rational(const std::string& token) {
    choi::Rational q(token);
    q.canonicalize();
    return q;
}

static void print_rect_fields(const choi::Rectangle* r) {
    if (r) {
        std::printf(",%.17g", r->area.approx());
        for (const auto& [x, y] : r->corners) std::printf(",%.17g,%.17g", x.approx(), y.approx());
        std::printf(",%s", r->type.c_str());
    } else {
        std::printf(",,,,,,,,,,");
    }
}

struct CheckCase {
    std::string name;
    std::vector<prs::Point> pts;
    bool has_ring = false;
    std::optional<choi::RealRoot> oracle_area;
    std::optional<std::string> oracle_type;
    std::vector<choi::Rectangle> oracle_corners;
};

static void run_check_case(const CheckCase& c) {
    if (!c.has_ring) return;
    try {
        const prs::SimplePolygon P(c.pts);
        int k = 0;
        for (int i = 0; i < P.size(); ++i) k += P.is_reflex(i);
        const auto t0 = std::chrono::steady_clock::now();
        const auto by_type = choi::largest_rectangles_by_type_all(P);
        const auto full_all = choi::largest_detail::overall_optima(by_type);
        const double full_secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

        const auto t1 = std::chrono::steady_clock::now();
        const auto pruned_all = choi::largest_all(P, nullptr, 1);
        const double pruned_secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();

        bool exact_agree = !full_all.empty() && full_all.size() == pruned_all.size();
        for (size_t i = 0; exact_agree && i < full_all.size(); ++i) {
            exact_agree = full_all[i].area == pruned_all[i].area &&
                          full_all[i].type == pruned_all[i].type &&
                          choi::largest_detail::compare_corners(full_all[i], pruned_all[i]) == 0;
        }

        const bool has_oracle = c.oracle_area.has_value() || c.oracle_type.has_value() || !c.oracle_corners.empty();
        std::string exact_oracle = "n/a";
        if (has_oracle) {
            bool ok = !full_all.empty() && !pruned_all.empty();
            if (ok && c.oracle_area)
                ok = full_all.front().area == *c.oracle_area && pruned_all.front().area == *c.oracle_area;
            if (ok && c.oracle_type)
                ok = full_all.front().type == *c.oracle_type && pruned_all.front().type == *c.oracle_type;
            if (ok && !c.oracle_corners.empty()) {
                const auto want = choi::largest_detail::canonical_optima(c.oracle_corners);
                ok = full_all.size() == want.size() && pruned_all.size() == want.size();
                for (size_t i = 0; ok && i < want.size(); ++i) {
                    ok = choi::largest_detail::compare_corners(full_all[i], want[i]) == 0 &&
                         choi::largest_detail::compare_corners(pruned_all[i], want[i]) == 0;
                }
            }
            exact_oracle = ok ? "ok" : "FAIL";
        }

        const choi::Rectangle* full_rep = full_all.empty() ? nullptr : &full_all.front();
        const choi::Rectangle* pruned_rep = pruned_all.empty() ? nullptr : &pruned_all.front();
        std::printf("%s,%d,%d,check,%.6f,%.6f,%s,%s", c.name.c_str(), P.size(), k, full_secs, pruned_secs,
                    exact_agree ? "true" : "false", exact_oracle.c_str());
        print_rect_fields(full_rep);
        print_rect_fields(pruned_rep);
        std::printf(",\n");
        std::fflush(stdout);
    } catch (const std::exception& e) {
        const std::string msg = sanitize_csv(e.what());
        std::printf("%s,%zu,,error,,,,,,,,,,,,,,,,,,,,,,,,,%s\n", c.name.c_str(), c.pts.size(), msg.c_str());
        std::fflush(stdout);
    }
}

static int run_check_mode(const char* path) {
    std::ifstream in(path);
    if (!in) return 2;
    std::printf("case,n,reflex,part,seconds_full,seconds_pruned,exact_agree,exact_oracle,"
                "area,x0,y0,x1,y1,x2,y2,x3,y3,type,"
                "pruned_area,px0,py0,px1,py1,px2,py2,px3,py3,pruned_type,message\n");
    std::string line;
    CheckCase cur;
    auto flush = [&] {
        run_check_case(cur);
        cur = CheckCase{};
    };
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.rfind("POLYGON ", 0) == 0) {
            flush();
            cur.name = line.substr(8);
        } else if (line.rfind("RING", 0) == 0) {
            cur.has_ring = true;
            cur.pts.clear();
            const char* p = line.c_str() + 4;
            char* end;
            for (;;) {
                const double x = std::strtod(p, &end);
                if (end == p) break;
                p = end;
                const double y = std::strtod(p, &end);
                p = end;
                cur.pts.emplace_back(prs::exact(x), prs::exact(y));
            }
        } else if (line.rfind("ORACLE_AREA ", 0) == 0) {
            cur.oracle_area = choi::RealRoot(parse_rational(line.substr(12)));
        } else if (line.rfind("ORACLE_TYPE ", 0) == 0) {
            cur.oracle_type = line.substr(12);
        } else if (line.rfind("ORACLE_CORNERS ", 0) == 0) {
            std::istringstream iss(line.substr(15));
            choi::Rectangle r;
            r.area = choi::RealRoot(choi::Rational(0));
            for (int i = 0; i < 4; ++i) {
                std::string sx, sy;
                if (!(iss >> sx >> sy)) {
                    std::cerr << "invalid ORACLE_CORNERS line for " << cur.name << "\n";
                    return 2;
                }
                r.corners[static_cast<size_t>(i)] = {choi::RealRoot(parse_rational(sx)),
                                                     choi::RealRoot(parse_rational(sy))};
            }
            cur.oracle_corners.push_back(std::move(r));
        }
    }
    flush();
    return 0;
}

static void row(const std::string& name, int n, int k, const std::string& part, double secs, const choi::Rectangle* r) {
    std::printf("%s,%d,%d,%s,%.6f", name.c_str(), n, k, part.c_str(), secs);
    print_rect_fields(r);
    std::printf("\n");
    std::fflush(stdout);
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: choi_benchmark <rings file> [repeats] [threads]\n"
                  << "       choi_benchmark --check <case file>\n";
        return 2;
    }
    if (std::string(argv[1]) == "--check") {
        if (argc < 3) {
            std::cerr << "usage: choi_benchmark --check <case file>\n";
            return 2;
        }
        return run_check_mode(argv[2]);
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
