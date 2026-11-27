// Cost of type F's feasibility primitive at algebraic orientations (spec/06 6.2): ray shots
// with coordinates in Q(t*) (prs::FieldRayShooter) against the earlier O(n) scan.
//
// For polygons of growing size, each query picks an orientation t* (an irrational root in
// (0, 1) of a random quadratic), a chart q, an edge e and a point of e with a parameter
// in Q(t*), and shoots along the local +x axis, as a side of Gamma_theta(Z) is shot from its
// corner. Reported per polygon: triangles crossed per shot (mean, largest), time per shot,
// and time per scan of the same orientation (every vertex in local coordinates in Q(t*) and
// every edge tested against a small box at the source, as feasible_by_scan does).
//
//   experiment_f_feasibility [queries per polygon, default 200]
#include "choi/type_f.hpp"
#include "polygons.hpp"

#include <chrono>
#include <cstdio>
#include <iostream>
#include <random>

using choi::FieldValue;
using choi::Rational;
using choi::RealRoot;

int main(int argc, char** argv) {
    const int queries = argc > 1 ? std::atoi(argv[1]) : 200;
    std::mt19937_64 g(5);
    std::uniform_real_distribution<double> H(0.1, 0.9), C(0.2, 2.8);
    std::printf("%-8s %6s %8s %10s %10s %12s %12s\n", "polygon", "n", "shots", "faces/shot", "max faces", "us/shot", "us/scan");
    for (int k = 4; k <= 11; ++k) {
        for (int family = 0; family < 2; ++family) {
            const int target = 1 << k;
            const auto ring = family == 0 ? prs_test::star(target, 900 + k, 0.3) : prs_test::comb(target / 4, 900 + k);
            const prs::RayShooter R(ring);
            const prs::FieldRayShooter<FieldValue> FR(R);
            const prs::SimplePolygon& P = R.polygon();
            const int n = P.size();
            long shots = 0, faces = 0, maxf = 0;
            double shot_s = 0, scan_s = 0;
            for (int i = 0; i < queries; ++i) {
                // t* = -1 + sqrt(1 + c), the root in (0, 1) of t^2 + 2t - c.
                const Rational c = prs::exact(C(g));
                RealRoot ts;
                for (const auto& r : RealRoot::real_roots({-c, Rational(2), Rational(1)}))
                    if (r > RealRoot(Rational(0))) ts = r;
                const FieldValue t = FieldValue::generator(ts);
                const int q = static_cast<int>(g() % 4), e = static_cast<int>(g() % static_cast<unsigned>(n));
                const auto [px, py] = choi::world_axis(q, choi::Dir::PlusX);
                const FieldValue dx = FieldValue::polynomial(px, ts), dy = FieldValue::polynomial(py, ts);
                const prs::Point& a = P.vertex(e);
                const prs::Point& b = P.vertex(P.next(e));
                const FieldValue w = FieldValue(prs::exact(H(g))) + t / FieldValue(16);
                const FieldValue sx = FieldValue(a.x) + w * FieldValue(b.x - a.x), sy = FieldValue(a.y) + w * FieldValue(b.y - a.y);
                auto t0 = std::chrono::steady_clock::now();
                const auto h = FR.shoot_from_edge(P.input_edge(e), sx, sy, dx, dy);
                shot_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                ++shots;
                faces += h.faces_visited;
                maxf = std::max(maxf, h.faces_visited);
                // The scan at the same orientation: local coordinates of every vertex, and every
                // edge against a small box with a corner at the source.
                t0 = std::chrono::steady_clock::now();
                auto local = [&](const prs::Point& p) {
                    const choi::LocalLin l = choi::local_lin(p, q);
                    return std::make_pair(FieldValue::polynomial(l.X, ts), FieldValue::polynomial(l.Y, ts));
                };
                std::vector<std::pair<FieldValue, FieldValue>> V;
                for (int j = 0; j < n; ++j) V.push_back(local(P.vertex(j)));
                // The source in local coordinates: X = x + t y, Y = y - t x after the quarter turns.
                FieldValue x = sx, y = sy;
                for (int r = 0; r < q; ++r) {
                    FieldValue nx = y;
                    y = -x;
                    x = nx;
                }
                const FieldValue X = x + t * y, Y = y - t * x, eps(Rational(1, 1000000));
                long hits = 0;
                for (int j = 0; j < n; ++j)
                    hits += choi::TypeF::meets_open_box(V[j], V[P.next(j)], X, Y - eps, X + eps, Y);
                scan_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                (void)hits;
            }
            std::printf("%-8s %6d %8ld %10.2f %10ld %12.1f %12.1f\n", family == 0 ? "star" : "comb", n, shots,
                        double(faces) / double(shots), maxf, 1e6 * shot_s / shots, 1e6 * scan_s / shots);
            std::fflush(stdout);
        }
    }
    return 0;
}
