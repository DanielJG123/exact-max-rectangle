// Types C, D (Section 5) and E (Section 6): a self-check until a brute-force reference exists.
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

#include <chrono>
#include <iostream>
#include <map>
#include <random>

using choi::FieldValue;
using choi::LocalValue;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

static prs_test::Ring notched(int m, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> jit(-0.03, 0.03), depth(0.15, 0.45);
    prs_test::Ring r;
    const double cx[4] = {-1, 1, 1, -1}, cy[4] = {-1, -1, 1, 1};
    for (int k = 0; k < 4; ++k) {
        const double ax = cx[k], ay = cy[k], bx = cx[(k + 1) % 4], by = cy[(k + 1) % 4];
        const double nx = -(by - ay) / 2, ny = (bx - ax) / 2;
        r.emplace_back(ax + jit(g), ay + jit(g));
        for (int j = 0; j < m; ++j) {
            const double s0 = (j + 0.25) / m, s1 = (j + 0.5) / m, s2 = (j + 0.75) / m;
            const double d = depth(g);
            r.emplace_back(ax + s0 * (bx - ax) + jit(g) / 3, ay + s0 * (by - ay) + jit(g) / 3);
            r.emplace_back(ax + s1 * (bx - ax) + d * nx + jit(g), ay + s1 * (by - ay) + d * ny + jit(g));
            r.emplace_back(ax + s2 * (bx - ax) + jit(g) / 3, ay + s2 * (by - ay) + jit(g) / 3);
        }
    }
    return r;
}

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

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 3;
    const std::string only_type = argc > 2 ? argv[2] : "";
    const auto t0 = std::chrono::steady_clock::now();
    std::map<int, long> count;  // id[0] -> local maxima checked
    long n = 0, rotations = 0;
    for (int s = 0; s < polygons; ++s) {
        const auto ring = s % 3 == 1 ? prs_test::star(12, 200 + s, 0.05) : notched(1 + (s / 3) % 2, 200 + s);
        const prs::SimplePolygon P(ring);
        const choi::Mirror Mi(P);
        for (const prs::SimplePolygon* Q : {&P, &Mi.polygon()}) {
            const choi::EventMap M(*Q);
            for (int u = 0; u < Q->size(); ++u) {
                if (!Q->is_reflex(u) || !choi::DoubleStaircase::tangent_range(*Q, u)) continue;
                const std::string where = "polygon " + std::to_string(s) + (Q == &P ? "" : " (mirror)") + " u " + std::to_string(u);
                ++rotations;
                if (only_type.empty() || only_type == "C") {
                    try {
                        const choi::TypeC C(M, u);
                        const choi::TypeC recomputed(M, u, /*recompute=*/true);
                        check(same_family_maxima(C.maxima(), recomputed.maxima(), [](const auto& m) { return m.id; }),
                              where + ": incremental and recomputed C maxima differ");
                        for (const auto& m : C.maxima()) verify(*Q, u, m, where, n), ++count[m.id[0]];
                    } catch (const std::exception& e) {
                        check(false, where + " type C: " + e.what());
                    }
                }
                if (Q != &P) continue;
                if (only_type.empty() || only_type == "D") try {
                    const choi::TypeD D(M, u);
                    for (const auto& m : D.maxima()) verify(*Q, u, m, where, n), ++count[m.id[0]];
                } catch (const std::exception& e) {
                    check(false, where + " type D: " + e.what());
                }
                if (only_type.empty() || only_type == "E") try {
                    const choi::TypeE E(M, u);
                    for (const auto& m : E.maxima()) verify(*Q, u, m, where, n), ++count[m.id[0]];
                } catch (const std::exception& e) {
                    check(false, where + " type E: " + e.what());
                }
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "rotations " << rotations << ", local maxima checked " << n << " (C1 " << count[31] << ", C2 " << count[32]
              << ", C3 " << count[33] << ", D1 " << count[41] << ", D2 " << count[42] << ", E1 " << count[51] << ", E2 " << count[52] << ", E3 " << count[53] << "), " << secs << " s\n";
    std::cout << "test_type_cd: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
