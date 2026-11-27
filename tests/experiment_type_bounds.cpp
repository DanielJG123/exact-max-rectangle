// Count whole rotations using the production solvers. A witness run compares B3
// midpoint endpoints with the independent polygon-boundary reference.
#include "b_reference.hpp"
#include "choi/type_b.hpp"
#include "choi/type_b3.hpp"
#include "choi/type_cd.hpp"
#include "notched_ring.hpp"

#include <iomanip>
#include <iostream>

namespace {

template <class Solver>
void measure(const choi::EventMap& map, int u, const char* type, const std::string& label, int k) {
    choi::SweepStats s;
    const Solver solver(map, u, false, &s);
    std::cout << label << ',' << map.polygon().size() << ',' << k << ',' << u << ',' << type
              << ',' << s.batches << ',' << s.generated << ',' << s.peak_generated
              << ',' << s.scanned_steps << ',' << s.peak_scanned << ',' << s.pair_attempts << ',' << s.peak_pairs
              << ',' << s.full_ray_scans << ',' << s.full_other_scans << ',' << solver.maxima().size() << std::endl;
}

// The paper's B3 (type_b3.hpp) in the same columns: families = theta_Z found, scanned =
// containment checks, pairs = (e, v) pairs, peak_pairs = most triangles crossed by one shot.
void measure_b3(const choi::EventMap& map, int u, const std::string& label, int k) {
    choi::TypeB3::Stats s;
    const choi::TypeB3 solver(map, u, false, nullptr, &s);
    std::cout << label << ',' << map.polygon().size() << ',' << k << ',' << u << ",B3,0," << s.theta_z << ",0,"
              << s.checks << ",0," << s.pairs << ',' << s.max_faces << ",0,0," << solver.maxima().size() << std::endl;
}

bool on_edge(const prs::SimplePolygon& p, int e, const choi::Angle& at, const choi::LocalValue& point) {
    const auto a = choi::local_at(p.vertex(e), at), b = choi::local_at(p.vertex(p.next(e)), at);
    return sgn((b.x - a.x) * (point.y - a.y) - (b.y - a.y) * (point.x - a.x)) == 0 &&
           choi::on_closed_segment(a, b, point);
}

bool witness(const choi::EventMap& map, const bref::Reference& reference, int u) {
    using choi::operator*;
    using choi::operator-;
    const auto& p = map.polygon();
    const auto interval = *choi::DoubleStaircase::tangent_range(p, u);
    const choi::TypeB3Sweep solver(map, u, true);
    for (const auto& m : solver.maxima()) {
        if (!m.endpoint || m.edge < 0 || !(interval.first < m.th && m.th < interval.second)) continue;
        const int q = m.th.quadrant();
        const bref::DS z{bref::Pattern::B3_TR, u, -1, -1, m.right, m.edge, bref::Shape::Mid};
        const auto area = reference.area(z, q);
        const auto slope = choi::derivative(area.N) * area.D - area.N * choi::derivative(area.D);
        const int slope_sign = choi::sign_at(slope, m.th.t);
        if (!slope_sign) continue;
        const auto r = reference.rectangle(z, q);
        const choi::LocalValue bl{choi::value_at(r.L, m.th.t), choi::value_at(r.B, m.th.t)};
        const choi::LocalValue tr{choi::value_at(r.R, m.th.t), choi::value_at(r.T, m.th.t)};
        bool on_boundary = false, at_vertex = false;
        for (int i = 0; i < p.size(); ++i) {
            const auto v = choi::local_at(p.vertex(i), m.th);
            if (v.x == bl.x && v.y == bl.y) at_vertex = true;
            if (on_edge(p, i, m.th, tr)) on_boundary = true;
        }
        if (on_boundary || at_vertex || !on_edge(p, m.edge, m.th, bl)) continue;
        const auto maxima = reference.local_maxima(z);
        const bool confirmed = std::any_of(maxima.begin(), maxima.end(), [&](const auto& other) {
            return other.endpoint && other.th.q == q && other.th.t == m.th.t && other.area == m.area;
        });
        if (!confirmed) continue;
        bool in_list = false;
        for (const auto* list : {&map.C(u, m.right), &map.C(m.right, u)})
            for (const auto& entry : *list)
                if (entry.th.t == m.th.t) in_list = true;
        choi::DoubleStaircase staircase(map, u);
        staircase.advance_to(m.th);
        const auto next = staircase.peek();
        std::cout << std::setprecision(15) << "u=" << u << " e=" << m.edge << " v=" << m.right
                  << " chart=" << q << " t=" << m.th.t.approx() << " area=" << m.area.approx()
                  << " derivative_sign=" << slope_sign << " in_either_C_list_mod_quarter_turn=" << in_list
                  << " at_staircase_event=" << (next && *next == m.th);
        for (int i = 0; i < p.size(); ++i) {
            if (on_edge(p, i, m.th, {tr.x, bl.y})) std::cout << " bottom_right_on_edge=" << i;
            if (on_edge(p, i, m.th, {bl.x, tr.y})) std::cout << " top_left_on_edge=" << i;
            const auto v = choi::local_at(p.vertex(i), m.th);
            if (v.y == bl.y && bl.x < v.x && v.x < tr.x) std::cout << " bottom_contact=" << i;
            if (v.x == bl.x && bl.y < v.y && v.y < tr.y) std::cout << " left_contact=" << i;
        }
        std::cout << std::endl;
        return true;
    }
    return false;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "usage: experiment_type_bounds notched|star size seed first|all|witness\n";
        return 2;
    }
    try {
        const std::string shape = argv[1], mode = argv[4];
        const int size = std::stoi(argv[2]), seed = std::stoi(argv[3]);
        if ((shape != "notched" && shape != "star") || (mode != "first" && mode != "all" && mode != "witness") ||
            size < (shape == "star" ? 4 : 1)) return 2;
        const prs::SimplePolygon p(shape == "notched" ? choi_test::notched(size, seed) : prs_test::star(size, seed, 0.05));
        const choi::EventMap map(p);
        std::vector<int> tops;
        int k = 0;
        for (int u = 0; u < p.size(); ++u) {
            if (!p.is_reflex(u)) continue;
            ++k;
            if (choi::DoubleStaircase::tangent_range(p, u)) tops.push_back(u);
        }
        if (mode == "witness") {
            const bref::Reference reference(p);
            for (int u : tops) if (witness(map, reference, u)) return 0;
            return 1;
        }
        std::cout << "shape,n,k,u,type,batches,families,peak_families,scanned,peak_scanned,pairs,peak_pairs,"
                     "C_foot_edge_scans,C_other_scans,maxima\n";
        for (int u : tops) {
            measure<choi::TypeB3Sweep>(map, u, "B3 sweep", shape, k);
            measure_b3(map, u, shape, k);
            measure<choi::TypeE>(map, u, "E", shape, k);
            measure<choi::TypeC>(map, u, "C", shape, k);
            if (mode == "first") break;
        }
        return tops.empty() ? 1 : 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
