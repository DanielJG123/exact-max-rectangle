// Types C, D (Section 5) and E (Section 6): a self-check until a brute-force reference exists.
//
//   test_type_cd [polygons, default 3] [only type: C, D, E or all] [only polygon, from 0]
// Invalid arguments exit with status 2.
//
// Every reported local maximum must be a rectangle in P with its top side through u, checked
// exactly at the reported (algebraic) orientation, independently of the staircases: positive
// sides, u on the closed top side (it reaches a corner at the end of an interval), the area equal to (R - L)(T - B) / (1 + t^2), and no
// edge of P meeting the open rectangle. This catches false rectangles; it cannot show that
// none is missing.
#include "compare_family_maxima.hpp"
#include "choi/mirror.hpp"
#include "choi/type_cd.hpp"
#include "polygons.hpp"
#include "notched_ring.hpp"

#include <cerrno>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <random>

using choi::FieldValue;
using choi::LocalValue;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

// The portable notched square (tests/notched_ring.hpp): the same polygon on every platform
// (review 5; std::uniform_real_distribution and argument order are implementation-defined).
using choi_test::notched;

// The segment ab meets the open box (L, R) x (B, T) (Liang-Barsky, strict).
static bool meets_open_box(const LocalValue& a, const LocalValue& b, const std::array<FieldValue, 4>& box) {
    const FieldValue dx = b.x - a.x, dy = b.y - a.y;
    FieldValue t0(0), t1(1);
    // p t < q for all four sides.
    const std::pair<FieldValue, FieldValue> c[4] = {
        {-dx, a.x - box[0]}, {dx, box[2] - a.x}, {-dy, a.y - box[1]}, {dy, box[3] - a.y}};
    for (const auto& [p, q] : c) {
        if (sgn(p) == 0) {
            if (sgn(q) <= 0) return false;
            continue;
        }
        const FieldValue r = q / p;
        if (sgn(p) < 0) {
            if (r > t0) t0 = r;
        } else if (r < t1) {
            t1 = r;
        }
    }
    return t0 < t1;
}

static void verify(const prs::SimplePolygon& P, int u, const choi::LocalMaxF& m, const std::string& where, long& n) {
    ++n;
    const auto& b = m.box;
    const std::string w = where + " id " + std::to_string(m.id[0]) + " at " + std::to_string(m.th.approx());
    if (!check(b[0] < b[2] && b[1] < b[3], w + ": empty rectangle")) return;
    const LocalValue U = choi::local_at(P.vertex(u), m.th);
    check(sgn(U.y - b[3]) == 0 && b[0] <= U.x && U.x <= b[2],
          w + ": u not inside the top side: L " + std::to_string(b[0].approx()) + " B " + std::to_string(b[1].approx()) +
              " R " + std::to_string(b[2].approx()) + " T " + std::to_string(b[3].approx()) + " u (" +
              std::to_string(U.x.approx()) + ", " + std::to_string(U.y.approx()) + ") id" + [&] {
                  std::string z;
                  for (int k : m.id) z += " " + std::to_string(k);
                  return z;
              }());
    const FieldValue t = FieldValue::generator(m.th.t);
    const FieldValue area = (b[2] - b[0]) * (b[3] - b[1]) / (FieldValue(1) + t * t);
    check(area.to_root() == m.area, w + ": area differs from the rectangle's");
    for (int e = 0; e < P.size(); ++e)
        if (!check(!meets_open_box(choi::local_at(P.vertex(e), m.th), choi::local_at(P.vertex(P.next(e)), m.th), b),
                   w + ": edge " + std::to_string(e) + " enters the rectangle"))
            break;
}

template <class Solver>
static void verify_type(const choi::EventMap& M, int u, const std::string& where, long& n, std::map<int, long>& count) {
    try {
        const Solver incremental(M, u);
        const Solver recomputed(M, u, /*recompute=*/true);
        if (!check(same_family_maxima(incremental.maxima(), recomputed.maxima(), [](const auto& m) { return m.id; }),
                   where + ": incremental and recomputed maxima differ"))
            for (const auto* side : {&incremental, &recomputed}) {
                std::cerr << (side == &incremental ? "  incremental:" : "  recomputed:") << "\n";
                for (const auto& m : side->maxima()) {
                    std::cerr << "   ";
                    for (int k : m.id) std::cerr << " " << k;
                    std::cerr << " at " << m.th.quadrant() << " " << m.th.t.approx() << " area " << m.area.approx()
                              << (m.endpoint ? " end" : "") << "\n";
                }
            }
        for (const auto& m : incremental.maxima()) {
            verify(M.polygon(), u, m, where, n);
            ++count[m.id[0]];
        }
    } catch (const std::exception& e) {
        check(false, where + ": " + e.what());
    }
}

// A whole decimal integer in [lo, hi], or nothing (issue #61: std::atoi read "x" as 0).
static std::optional<int> parse_int(const char* text, int lo, int hi) {
    char* end = nullptr;
    errno = 0;
    const long v = std::strtol(text, &end, 10);
    if (end == text || *end != '\0' || errno == ERANGE || v < lo || v > hi) return std::nullopt;
    return static_cast<int>(v);
}

int main(int argc, char** argv) {
    // Every selector is validated, so that a mistyped one is an error rather than a run that
    // checks nothing and passes (issue #61).
    auto usage = [&](const std::string& why) {
        std::cerr << "test_type_cd: " << why << "\nusage: test_type_cd [polygons >= 1, default 3] [C|D|E|all] "
                     "[polygon index, from 0 to polygons - 1]\n";
        return 2;
    };
    if (argc > 4) return usage("too many arguments");
    int polygons = 3;
    if (argc > 1) {
        const auto v = parse_int(argv[1], 1, std::numeric_limits<int>::max());
        if (!v) return usage(std::string("bad polygon count '") + argv[1] + "'");
        polygons = *v;
    }
    std::string only_type = argc > 2 ? argv[2] : "";
    if (only_type == "all") only_type.clear();
    if (!only_type.empty() && only_type != "C" && only_type != "D" && only_type != "E")
        return usage("unknown type '" + only_type + "'");
    int only_polygon = -1;
    if (argc > 3) {
        const auto v = parse_int(argv[3], 0, polygons - 1);
        if (!v) return usage(std::string("bad polygon index '") + argv[3] + "' (indices start at 0)");
        only_polygon = *v;
    }
    const auto t0 = std::chrono::steady_clock::now();
    std::map<int, long> count;  // id[0] -> local maxima checked
    long n = 0, rotations = 0;
    // A selected polygon runs alone, so a huge selector does not loop over every skipped
    // index; the seed is unsigned, so 200 + s cannot overflow for any advertised count.
    const int s_first = only_polygon >= 0 ? only_polygon : 0;
    const int s_last = only_polygon >= 0 ? only_polygon + 1 : polygons;
    for (int s = s_first; s < s_last; ++s) {
        const auto ring = s % 3 == 1 ? prs_test::star(12, 200U + static_cast<unsigned>(s), 0.05)
                                     : notched(1 + (s / 3) % 2, 200U + static_cast<unsigned>(s));
        const prs::SimplePolygon P(ring);
        const choi::Mirror Mi(P);
        for (const prs::SimplePolygon* Q : {&P, &Mi.polygon()}) {
            const choi::EventMap M(*Q);
            for (int u = 0; u < Q->size(); ++u) {
                if (!Q->is_reflex(u) || !choi::DoubleStaircase::tangent_range(*Q, u)) continue;
                const std::string where = "polygon " + std::to_string(s) + (Q == &P ? "" : " (mirror)") + " u " + std::to_string(u);
                ++rotations;
                if (only_type.empty() || only_type == "C") verify_type<choi::TypeC>(M, u, where + " type C", n, count);
                if (Q != &P) continue;
                if (only_type.empty() || only_type == "D") verify_type<choi::TypeD>(M, u, where + " type D", n, count);
                if (only_type.empty() || only_type == "E") verify_type<choi::TypeE>(M, u, where + " type E", n, count);
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "rotations " << rotations << ", local maxima checked " << n << " (C1 " << count[31] << ", C2 " << count[32]
              << ", C3 " << count[33] << ", D1 " << count[41] << ", D2 " << count[42] << ", E1 " << count[51] << ", E2 " << count[52] << ", E3 " << count[53] << "), " << secs << " s\n";
    if (checks == 0) check(false, "no checks ran");  // a selection that checks nothing fails
    std::cout << "test_type_cd: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
