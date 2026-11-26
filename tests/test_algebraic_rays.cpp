// pedestrian-ray-shooting's walk with FLINT field values: rays from polygon vertices in
// directions (1, t), (-t, 1), (-1, -t), (t, -1) for irrational algebraic t, i.e. the
// rotated axes of Choi, Lee and Ahn's sweep at an event angle. Such a ray never passes
// through a rational vertex or runs along an edge, so its foot is its first crossing
// with an edge not incident to the source (or the source itself if it starts outward);
// that is computed by brute force in the same exact arithmetic and compared.
#include "choi/algebraic.hpp"
#include "polygons.hpp"
#include "prs/ray_shooter.hpp"

#include <iostream>
#include <random>

using choi::FieldValue;
using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 10) std::cerr << "FAILED: " << what << "\n";
}

int main() {
    std::mt19937_64 g(23);
    std::uniform_int_distribution<int> coef(-9, 9);
    // Irrational real roots of random quadratics and cubics.
    std::vector<RealRoot> angles;
    while (angles.size() < 12) {
        const int d = 2 + static_cast<int>(g() % 2);
        std::vector<Rational> c;
        for (int i = 0; i <= d; ++i) c.emplace_back(coef(g));
        if (c.back() == 0) continue;
        for (auto& r : RealRoot::real_roots(c))
            if (!r.is_rational()) angles.push_back(r);
    }
    for (int s = 0; s < 40; ++s) {
        const auto ring = s % 2 ? prs_test::star(6 + s, s, 0.05) : prs_test::comb(1 + s % 6, s);
        const prs::RayShooter rs(ring);
        const prs::SimplePolygon& P = rs.polygon();
        const prs::MeshWalker<FieldValue> walker(rs.mesh());
        const int n = P.size();
        for (int v = 0; v < n; ++v) {
            const RealRoot& root = angles[(v + s) % angles.size()];
            const FieldValue t = FieldValue::generator(root);
            const FieldValue one(1);
            const std::vector<std::pair<FieldValue, FieldValue>> dirs{{one, t}, {-t, one}, {-one, -t}, {t, -one}};
            const FieldValue sx(P.vertex(v).x), sy(P.vertex(v).y);
            for (const auto& [dx, dy] : dirs) {
                const auto hit = walker.from_vertex(v, sx, sy, dx, dy);
                // Brute force: does the ray start inside the interior angle at v?
                const prs::Point& a = P.vertex(P.next(v));
                const prs::Point& b = P.vertex(P.prev(v));
                const FieldValue ax = FieldValue(Rational(a.x - P.vertex(v).x)), ay = FieldValue(Rational(a.y - P.vertex(v).y));
                const FieldValue bx = FieldValue(Rational(b.x - P.vertex(v).x)), by = FieldValue(Rational(b.y - P.vertex(v).y));
                const int ca = sgn(ax * dy - ay * dx), cb = sgn(dx * by - dy * bx);
                const bool inside = P.is_reflex(v) ? !(ca <= 0 && cb <= 0) : (ca > 0 && cb > 0);
                if (!inside) {
                    check(sgn(hit.t_num) == 0, "outward ray stops at its source");
                    continue;
                }
                // First crossing t = num/den, den > 0, over edges not incident to v.
                bool have = false;
                FieldValue bn, bd;
                for (int i = 0; i < n; ++i) {
                    const int j = P.next(i);
                    if (i == v || j == v) continue;
                    const FieldValue px(P.vertex(i).x), py(P.vertex(i).y);
                    const FieldValue ex(Rational(P.vertex(j).x - P.vertex(i).x)), ey(Rational(P.vertex(j).y - P.vertex(i).y));
                    FieldValue den = dx * ey - dy * ex;
                    FieldValue tn = (px - sx) * ey - (py - sy) * ex;
                    FieldValue un = (px - sx) * dy - (py - sy) * dx;
                    if (sgn(den) == 0) continue;
                    if (sgn(den) < 0) {
                        den = -den;
                        tn = -tn;
                        un = -un;
                    }
                    if (sgn(tn) <= 0 || sgn(un) < 0 || sgn(un - den) > 0) continue;
                    if (!have || sgn(tn * bd - bn * den) < 0) {
                        bn = tn;
                        bd = den;
                        have = true;
                    }
                }
                check(have && sgn(hit.t_num * bd - bn * hit.t_den) == 0, "algebraic ray foot matches brute force");
            }
        }
    }
    std::cout << "test_algebraic_rays: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
