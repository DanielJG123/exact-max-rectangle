// FamilyEngine::run_shared (largest(), spec/08): types B2, C, D and E on one rotation of the
// double staircase must give exactly the maxima they give with an engine of their own (ids,
// orientation, exact area, endpoint flag, in the same order), for every reflex top vertex
// with a nonempty interval, on P and on its mirror image. So must B1, which listens to the
// same rotation with its own procedure (TypeB1::listener, spec/03 3.24). The shared run must
// also give the same maxima with the sweep's lazy isolation of condition roots turned off.
#include "choi/mirror.hpp"
#include "choi/type_b.hpp"
#include "choi/type_cd.hpp"
#include "notched_ring.hpp"
#include "polygons.hpp"

#include <iostream>

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
}

template <class A, class B, class Same>
static bool same_lists(const std::vector<A>& a, const std::vector<B>& b, Same same) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (!same(a[i], b[i])) return false;
    return true;
}
static bool same_f(const choi::LocalMaxF& x, const choi::LocalMaxF& y) {
    return x.id == y.id && x.th == y.th && x.area == y.area && x.endpoint == y.endpoint;
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 6;
    const int only_polygon = argc > 2 ? std::atoi(argv[2]) : -1;  // the suite runs one per entry
    long tops = 0, maxima = 0, b1_maxima = 0;
    for (int s = 0; s < polygons; ++s) {
        if (only_polygon >= 0 && s != only_polygon) continue;
        const auto ring = s % 3 == 1 ? prs_test::star(12, 200 + s, 0.05) : choi_test::notched(1 + (s / 3) % 2, 200 + s);
        const prs::SimplePolygon P(ring);
        const choi::Mirror Mi(P);
        for (const prs::SimplePolygon* Q : {&P, &Mi.polygon()}) {
            const bool mirror = Q != &P;
            const choi::EventMap M(*Q);
            for (int u = 0; u < Q->size(); ++u) {
                if (!Q->is_reflex(u) || !choi::DoubleStaircase::tangent_range(*Q, u)) continue;
                ++tops;
                const std::string where = "polygon " + std::to_string(s) + (mirror ? " mirror" : "") + " u " + std::to_string(u);
                choi::TypeB2 b2(*Q, u, choi::DeferredFamilies{});
                choi::TypeC c(*Q, u, choi::DeferredFamilies{});
                choi::TypeD d(*Q, u, choi::DeferredFamilies{});
                choi::TypeE e(*Q, u, choi::DeferredFamilies{});
                choi::TypeB1 b1(M, u, choi::DeferredFamilies{});
                const auto outs = choi::FamilyEngine::run_shared(
                    M, u, {{b2.generator(), b2.updater()}, {c.generator(), c.updater()}, {d.generator(), d.updater()}, {e.generator(), e.updater()}},
                    {b1.listener()});
                const choi::TypeB1 B1(M, u);
                check(same_lists(B1.maxima(), b1.maxima(),
                                 [](const choi::LocalMaxB& x, const choi::LocalMaxB& y) {
                                     return x.left == y.left && x.bottom == y.bottom && x.right == y.right && x.th == y.th &&
                                            x.area == y.area && x.endpoint == y.endpoint;
                                 }),
                      where + ": B1 differs");
                b1_maxima += static_cast<long>(b1.maxima().size());
                const choi::TypeB2 B2(M, u);
                check(same_lists(B2.maxima(), outs[0],
                                 [&](const choi::LocalMaxB2& x, const choi::LocalMaxF& y) {
                                     return x.kind == y.id[0] && x.left == y.id[1] && x.bottom == y.id[2] && x.right == y.id[3] &&
                                            x.edge == y.id[4] && x.th == y.th && x.area == y.area && x.endpoint == y.endpoint;
                                 }),
                      where + ": B2 differs");
                const choi::TypeC C(M, u);
                check(same_lists(C.maxima(), c.accept(M, outs[1]), same_f), where + ": C differs");
                const choi::TypeD D(M, u);
                check(same_lists(D.maxima(), outs[2], same_f), where + ": D differs");
                const choi::TypeE E(M, u);
                check(same_lists(E.maxima(), outs[3], same_f), where + ": E differs");
                // The same maxima with every condition root isolated up front (no lazy isolation, #160).
                {
                    choi::FamilyEngine::lazy_conditions().store(false);
                    choi::TypeB2 b2e(*Q, u, choi::DeferredFamilies{});
                    choi::TypeC ce(*Q, u, choi::DeferredFamilies{});
                    choi::TypeD de(*Q, u, choi::DeferredFamilies{});
                    choi::TypeE ee(*Q, u, choi::DeferredFamilies{});
                    const auto eager = choi::FamilyEngine::run_shared(
                        M, u, {{b2e.generator(), b2e.updater()}, {ce.generator(), ce.updater()}, {de.generator(), de.updater()}, {ee.generator(), ee.updater()}});
                    choi::FamilyEngine::lazy_conditions().store(true);
                    for (size_t k = 0; k < 4; ++k)
                        check(same_lists(outs[k], eager[k], same_f), where + ": part " + std::to_string(k) + " differs without lazy isolation");
                }
                maxima += static_cast<long>(outs[0].size() + outs[1].size() + outs[2].size() + outs[3].size());
            }
        }
    }
    std::cout << "top vertices " << tops << ", maxima from the shared runs " << maxima << " (B2 to E), " << b1_maxima << " (B1)\n";
    std::cout << "test_shared_families: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
