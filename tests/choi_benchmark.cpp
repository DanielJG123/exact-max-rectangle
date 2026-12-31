// Benchmark: the largest rectangle of each polygon in a rings file, timed per type, through the
// library's own entry point (largest_rectangles_by_type with its timing hook). Not part of
// the suite; driven by tools/benchmark.py.
//
//   choi_benchmark [--stats] <rings file> [repeats, default 1] [threads]
//   choi_benchmark --check <case file>
//   choi_benchmark --verify-box <case file>
//
// With `threads` (0: all hardware threads), only the pruned largest(P, stats, threads) is
// timed instead, one row per polygon with part "largest" (spec/03 3.22). With `--stats` in
// pruned mode, extra rows are also emitted for the fastest repeat's LargestStats stages
// ("stage_setup", "stage_a_to_e", "stage_f_generate", "stage_f_evaluate") and F pruning
// work counters ("counter_f_evaluated", "counter_f_pruned"), and the candidates the final exact
// containment gate rejected ("counter_invalid_candidates": 0 in a correct solver, issue #155).
//
// With `--check`, runs both the full per-type solver (largest_rectangles_by_type_all) and the
// pruned single-thread solver (largest_all), compares their full tied optimum sets with exact
// algebraic equality, independently verifies exact rectangle geometry, exact area consistency,
// and exact polygon containment on every returned optimum (certified arb enclosures with exact
// qqbar fallback), checks any exact rational ORACLE_AREA / ORACLE_TYPE / ORACLE_CORNERS
// directives, and emits one CSV row per returned optimum.
//
// With `--verify-box`, checks explicit rational BOX records against RING polygons using the
// same independent exact geometry verifier.
//
// Input: "POLYGON <name>" then "RING x0 y0 x1 y1 ..." (as tools/compare_projectmir_results.py
// writes). Output, CSV on stdout, one row per polygon and timed part:
//   case,n,reflex,part,seconds,area,x0,y0,x1,y1,x2,y2,x3,y3,type
// part is a type (its largest rectangle, if any), "setup" (shared preprocessing) or "total"
// (the whole call, with the largest rectangle overall). With repeats > 1 every time is the
// minimum over the repeats (the results are the same each time). A polygon the library
// rejects gets one row with part "error" and the message in place of the area.
#include "choi/largest.hpp"

#include <algorithm>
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

namespace exact_check {

struct Ball {
    arb_t v;
    Ball() { arb_init(v); }
    Ball(const Ball& o) {
        arb_init(v);
        arb_set(v, o.v);
    }
    Ball(Ball&& o) noexcept {
        arb_init(v);
        arb_swap(v, o.v);
    }
    Ball& operator=(Ball o) noexcept {
        arb_swap(v, o.v);
        return *this;
    }
    ~Ball() { arb_clear(v); }

    static Ball from_root(const choi::RealRoot& r, slong prec) {
        Ball b;
        r.enclosure(b.v, prec);
        return b;
    }
    static Ball from_rational(const choi::Rational& q, slong prec) {
        Ball b;
        fmpq_t f;
        fmpq_init(f);
        choi::detail::to_fmpq(f, q);
        arb_set_fmpq(b.v, f, prec);
        fmpq_clear(f);
        return b;
    }
};

static Ball b_add(const Ball& a, const Ball& b, slong prec) {
    Ball r;
    arb_add(r.v, a.v, b.v, prec);
    return r;
}
static Ball b_sub(const Ball& a, const Ball& b, slong prec) {
    Ball r;
    arb_sub(r.v, a.v, b.v, prec);
    return r;
}
static Ball b_mul(const Ball& a, const Ball& b, slong prec) {
    Ball r;
    arb_mul(r.v, a.v, b.v, prec);
    return r;
}
static Ball b_div(const Ball& a, const Ball& b, slong prec) {
    Ball r;
    arb_div(r.v, a.v, b.v, prec);
    return r;
}

static choi::RealRoot r_add(const choi::RealRoot& a, const choi::RealRoot& b) {
    choi::RealRoot r;
    qqbar_add(r.raw(), a.raw(), b.raw());
    return r;
}
static choi::RealRoot r_sub(const choi::RealRoot& a, const choi::RealRoot& b) {
    choi::RealRoot r;
    qqbar_sub(r.raw(), a.raw(), b.raw());
    return r;
}
static choi::RealRoot r_mul(const choi::RealRoot& a, const choi::RealRoot& b) {
    choi::RealRoot r;
    qqbar_mul(r.raw(), a.raw(), b.raw());
    return r;
}
static choi::RealRoot r_div(const choi::RealRoot& a, const choi::RealRoot& b) {
    choi::RealRoot r;
    qqbar_div(r.raw(), a.raw(), b.raw());
    return r;
}

// Independently verifies exact rectangle geometry, exact positive area equality with
// r.area, and exact polygon containment (open rectangle meets no edge of P, and centre is
// strictly inside P) using exact qqbar arithmetic accelerated by certified arb enclosures.
static bool exact_rect_in_polygon(const prs::SimplePolygon& P, const choi::Rectangle& r) {
    const choi::RealRoot zero(choi::Rational(0));
    const choi::RealRoot one(choi::Rational(1));
    const choi::RealRoot half(choi::Rational(1, 2));
    if (!(r.area > zero)) return false;

    const auto& c = r.corners;
    const auto e0x = r_sub(c[1].first, c[0].first), e0y = r_sub(c[1].second, c[0].second);
    const auto e1x = r_sub(c[2].first, c[1].first), e1y = r_sub(c[2].second, c[1].second);
    const auto e2x = r_sub(c[3].first, c[2].first), e2y = r_sub(c[3].second, c[2].second);
    const auto e3x = r_sub(c[0].first, c[3].first), e3y = r_sub(c[0].second, c[3].second);

    // Opposite sides must be exact negatives of each other.
    if (r_add(e0x, e2x) != zero || r_add(e0y, e2y) != zero) return false;
    if (r_add(e1x, e3x) != zero || r_add(e1y, e3y) != zero) return false;

    // Adjacent sides must be perpendicular.
    const auto dot01 = r_add(r_mul(e0x, e1x), r_mul(e0y, e1y));
    if (dot01 != zero) return false;

    // Counterclockwise cross product must equal the reported exact area.
    const auto cross01 = r_sub(r_mul(e0x, e1y), r_mul(e0y, e1x));
    if (cross01 != r.area) return false;

    const auto l0_sq = r_add(r_mul(e0x, e0x), r_mul(e0y, e0y));
    const auto l1_sq = r_add(r_mul(e1x, e1x), r_mul(e1y, e1y));
    if (!(l0_sq > zero) || !(l1_sq > zero)) return false;

    const slong prec = 128;
    const Ball bc0x = Ball::from_root(c[0].first, prec), bc0y = Ball::from_root(c[0].second, prec);
    const Ball be0x = Ball::from_root(e0x, prec), be0y = Ball::from_root(e0y, prec);
    const Ball be1x = Ball::from_root(e1x, prec), be1y = Ball::from_root(e1y, prec);
    const Ball bl0 = Ball::from_root(l0_sq, prec), bl1 = Ball::from_root(l1_sq, prec);
    const Ball bhalf = Ball::from_rational(choi::Rational(1, 2), prec);
    const Ball bcx = b_mul(bl0, bhalf, prec), bcy = b_mul(bl1, bhalf, prec);

    const int n = P.size();
    std::vector<Ball> bx(static_cast<size_t>(n)), by(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        const auto& v = P.vertex(i);
        const Ball dx = b_sub(Ball::from_rational(v.x, prec), bc0x, prec);
        const Ball dy = b_sub(Ball::from_rational(v.y, prec), bc0y, prec);
        bx[static_cast<size_t>(i)] = b_add(b_mul(dx, be0x, prec), b_mul(dy, be0y, prec), prec);
        by[static_cast<size_t>(i)] = b_add(b_mul(dx, be1x, prec), b_mul(dy, be1y, prec), prec);
    }

    // Lazily compute exact (X, Y) in the rectangle's orthogonal frame [0, l0_sq] x [0, l1_sq].
    std::vector<std::optional<std::pair<choi::RealRoot, choi::RealRoot>>> exact_v(static_cast<size_t>(n));
    auto get_exact = [&](int i) -> const std::pair<choi::RealRoot, choi::RealRoot>& {
        auto& slot = exact_v[static_cast<size_t>(i)];
        if (!slot) {
            const auto& v = P.vertex(i);
            const auto dx = r_sub(choi::RealRoot(v.x), c[0].first);
            const auto dy = r_sub(choi::RealRoot(v.y), c[0].second);
            slot.emplace(r_add(r_mul(dx, e0x), r_mul(dy, e0y)),
                         r_add(r_mul(dx, e1x), r_mul(dy, e1y)));
        }
        return *slot;
    };

    auto exact_meets_open_box = [&](int i, int j) {
        const auto& [ax, ay] = get_exact(i);
        const auto& [bex, bey] = get_exact(j);
        choi::RealRoot lo = zero, hi = one;
        bool lo_open = false, hi_open = false;
        auto clip = [&](const choi::RealRoot& p0, const choi::RealRoot& d, const choi::RealRoot& lim, bool upper) {
            const int sd = qqbar_sgn_re(d.raw());
            if (sd == 0) return upper ? (p0 < lim) : (p0 > lim);
            const choi::RealRoot t = r_div(r_sub(lim, p0), d);
            if (upper == (sd > 0)) {
                if (t < hi || (t == hi && !hi_open)) hi = t, hi_open = true;
            } else if (t > lo || (t == lo && !lo_open)) {
                lo = t, lo_open = true;
            }
            return true;
        };
        const auto dx = r_sub(bex, ax), dy = r_sub(bey, ay);
        if (!clip(ax, dx, zero, false) || !clip(ax, dx, l0_sq, true) ||
            !clip(ay, dy, zero, false) || !clip(ay, dy, l1_sq, true))
            return false;
        return lo < hi || (lo == hi && !lo_open && !hi_open);
    };

    for (int i = 0; i < n; ++i) {
        const int j = P.next(i);
        const Ball& xi = bx[static_cast<size_t>(i)];
        const Ball& yi = by[static_cast<size_t>(i)];
        const Ball& xj = bx[static_cast<size_t>(j)];
        const Ball& yj = by[static_cast<size_t>(j)];
        // Certified disjointness from open box (0, l0_sq) x (0, l1_sq).
        if (arb_is_nonpositive(xi.v) && arb_is_nonpositive(xj.v)) continue;
        if (arb_is_nonpositive(yi.v) && arb_is_nonpositive(yj.v)) continue;
        const Ball l0_xi = b_sub(bl0, xi, prec), l0_xj = b_sub(bl0, xj, prec);
        if (arb_is_nonpositive(l0_xi.v) && arb_is_nonpositive(l0_xj.v)) continue;
        const Ball l1_yi = b_sub(bl1, yi, prec), l1_yj = b_sub(bl1, yj, prec);
        if (arb_is_nonpositive(l1_yi.v) && arb_is_nonpositive(l1_yj.v)) continue;
        // Certified vertex intrusion.
        if (arb_is_positive(xi.v) && arb_is_positive(l0_xi.v) &&
            arb_is_positive(yi.v) && arb_is_positive(l1_yi.v))
            return false;
        if (exact_meets_open_box(i, j)) return false;
    }

    // Center (l0_sq / 2, l1_sq / 2) cannot lie on any edge here; decide parity exactly.
    const auto cx = r_mul(l0_sq, half), cy = r_mul(l1_sq, half);
    auto above_cy = [&](int idx) {
        const Ball diff = b_sub(by[static_cast<size_t>(idx)], bcy, prec);
        if (arb_is_positive(diff.v)) return true;
        if (arb_is_nonpositive(diff.v)) return false;
        return get_exact(idx).second > cy;
    };
    bool inside = false;
    for (int i = 0; i < n; ++i) {
        const int j = P.next(i);
        if (above_cy(i) == above_cy(j)) continue;
        const Ball& xi = bx[static_cast<size_t>(i)];
        const Ball& yi = by[static_cast<size_t>(i)];
        const Ball& xj = bx[static_cast<size_t>(j)];
        const Ball& yj = by[static_cast<size_t>(j)];
        const Ball denom = b_sub(yj, yi, prec);
        bool right_of_cx = false;
        bool decided = false;
        if (!arb_contains_zero(denom.v)) {
            const Ball cross_x = b_add(xi, b_div(b_mul(b_sub(bcy, yi, prec), b_sub(xj, xi, prec), prec), denom, prec), prec);
            const Ball diff = b_sub(cross_x, bcx, prec);
            if (arb_is_positive(diff.v)) {
                right_of_cx = true;
                decided = true;
            } else if (arb_is_nonpositive(diff.v)) {
                right_of_cx = false;
                decided = true;
            }
        }
        if (!decided) {
            const auto& [ax, ay] = get_exact(i);
            const auto& [bex, bey] = get_exact(j);
            const auto cross_x = r_add(ax, r_div(r_mul(r_sub(cy, ay), r_sub(bex, ax)), r_sub(bey, ay)));
            right_of_cx = cross_x > cx;
        }
        if (right_of_cx) inside = !inside;
    }
    return inside;
}

}  // namespace exact_check

struct CheckCase {
    std::string name;
    std::vector<prs::Point> pts;
    bool has_ring = false;
    std::optional<choi::RealRoot> oracle_area;
    std::optional<std::string> oracle_type;
    std::vector<choi::Rectangle> oracle_corners;
    std::vector<choi::Rectangle> boxes;
};

static void print_check_error_row(const std::string& name, size_t n, const std::string& msg) {
    std::printf("%s,%zu,,error", name.c_str(), n);
    for (int i = 0; i < 28; ++i) std::putchar(',');
    std::printf("%s\n", msg.c_str());
    std::fflush(stdout);
}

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

        // Independently verify exact geometry, positive area, and containment on every optimum.
        bool exact_valid = !full_all.empty();
        for (const auto& r : full_all) {
            if (!exact_check::exact_rect_in_polygon(P, r)) {
                exact_valid = false;
                break;
            }
        }
        if (exact_valid && !exact_agree) {
            if (pruned_all.empty()) exact_valid = false;
            for (const auto& r : pruned_all) {
                if (!exact_check::exact_rect_in_polygon(P, r)) {
                    exact_valid = false;
                    break;
                }
            }
        }

        const bool has_oracle = c.oracle_area.has_value() || c.oracle_type.has_value() || !c.oracle_corners.empty();
        std::string exact_oracle = "n/a";
        if (has_oracle) {
            bool ok = !full_all.empty() && !pruned_all.empty();
            if (ok && c.oracle_area) {
                for (const auto& r : full_all) ok = ok && r.area == *c.oracle_area;
                for (const auto& r : pruned_all) ok = ok && r.area == *c.oracle_area;
            }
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

        const size_t rows_to_emit = std::max<size_t>(1, full_all.size());
        for (size_t i = 0; i < rows_to_emit; ++i) {
            const choi::Rectangle* full_rep = i < full_all.size() ? &full_all[i] : nullptr;
            const choi::Rectangle* pruned_rep = i < pruned_all.size() ? &pruned_all[i] : nullptr;
            std::printf("%s,%d,%d,check,%zu,%zu,%.6f,%.6f,%s,%s,%s", c.name.c_str(), P.size(), k, i,
                        full_all.size(), full_secs, pruned_secs, exact_agree ? "true" : "false",
                        exact_oracle.c_str(), exact_valid ? "true" : "false");
            print_rect_fields(full_rep);
            print_rect_fields(pruned_rep);
            std::printf(",\n");
        }
        std::fflush(stdout);
    } catch (const std::exception& e) {
        print_check_error_row(c.name, c.pts.size(), sanitize_csv(e.what()));
    }
}

static int run_check_mode(const char* path, bool verify_box_only) {
    std::ifstream in(path);
    if (!in) return 2;
    if (verify_box_only) {
        std::printf("case,box_index,exact_valid\n");
    } else {
        std::printf("case,n,reflex,part,opt_index,opt_count,seconds_full,seconds_pruned,"
                    "exact_agree,exact_oracle,exact_valid,"
                    "area,x0,y0,x1,y1,x2,y2,x3,y3,type,"
                    "pruned_area,px0,py0,px1,py1,px2,py2,px3,py3,pruned_type,message\n");
    }
    std::string line;
    CheckCase cur;
    auto flush = [&] {
        if (!cur.has_ring) {
            cur = CheckCase{};
            return;
        }
        if (verify_box_only) {
            const prs::SimplePolygon P(cur.pts);
            for (size_t i = 0; i < cur.boxes.size(); ++i) {
                const bool ok = exact_check::exact_rect_in_polygon(P, cur.boxes[i]);
                std::printf("%s,%zu,%s\n", cur.name.c_str(), i, ok ? "true" : "false");
            }
            std::fflush(stdout);
        } else {
            run_check_case(cur);
        }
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
        } else if (line.rfind("BOX ", 0) == 0) {
            std::istringstream iss(line.substr(4));
            std::string sa;
            if (!(iss >> sa)) {
                std::cerr << "invalid BOX line for " << cur.name << "\n";
                return 2;
            }
            choi::Rectangle r;
            r.area = choi::RealRoot(parse_rational(sa));
            for (int i = 0; i < 4; ++i) {
                std::string sx, sy;
                if (!(iss >> sx >> sy)) {
                    std::cerr << "invalid BOX line for " << cur.name << "\n";
                    return 2;
                }
                r.corners[static_cast<size_t>(i)] = {choi::RealRoot(parse_rational(sx)),
                                                     choi::RealRoot(parse_rational(sy))};
            }
            cur.boxes.push_back(std::move(r));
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
        std::cerr << "usage: choi_benchmark [--stats] <rings file> [repeats] [threads]\n"
                  << "       choi_benchmark --check <case file>\n"
                  << "       choi_benchmark --verify-box <case file>\n";
        return 2;
    }
    if (std::string(argv[1]) == "--check" || std::string(argv[1]) == "--verify-box") {
        if (argc < 3) {
            std::cerr << "usage: choi_benchmark " << argv[1] << " <case file>\n";
            return 2;
        }
        return run_check_mode(argv[2], std::string(argv[1]) == "--verify-box");
    }
    int argi = 1;
    bool emit_stats = false;
    if (std::string(argv[argi]) == "--stats") {
        emit_stats = true;
        ++argi;
    }
    if (argi >= argc) {
        std::cerr << "usage: choi_benchmark [--stats] <rings file> [repeats] [threads]\n";
        return 2;
    }
    const char* rings_path = argv[argi];
    const int repeats = argc > argi + 1 ? std::max(1, std::atoi(argv[argi + 1])) : 1;
    const bool pruned = argc > argi + 2;
    const int threads = pruned ? std::atoi(argv[argi + 2]) : 1;
    std::FILE* f = std::fopen(rings_path, "r");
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
                    choi::LargestStats best_st;
                    std::optional<choi::Rectangle> r;
                    for (int rep = 0; rep < repeats; ++rep) {
                        choi::LargestStats st;
                        const auto t0 = std::chrono::steady_clock::now();
                        r = choi::largest(P, emit_stats ? &st : nullptr, threads);
                        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                        if (rep == 0 || s < best) {
                            best = s;
                            best_st = st;
                        }
                    }
                    row(name, P.size(), k, "largest", best, r ? &*r : nullptr);
                    if (emit_stats) {
                        row(name, P.size(), k, "stage_setup", best_st.setup_seconds, nullptr);
                        row(name, P.size(), k, "stage_a_to_e", best_st.a_to_e_seconds, nullptr);
                        row(name, P.size(), k, "stage_f_generate", best_st.f_generate_seconds, nullptr);
                        row(name, P.size(), k, "stage_f_evaluate", best_st.f_evaluate_seconds, nullptr);
                        row(name, P.size(), k, "counter_f_evaluated", static_cast<double>(best_st.f_evaluated), nullptr);
                        row(name, P.size(), k, "counter_f_pruned", static_cast<double>(best_st.f_pruned), nullptr);
                        row(name, P.size(), k, "counter_invalid_candidates", static_cast<double>(best_st.invalid_candidates),
                            nullptr);
                    }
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
