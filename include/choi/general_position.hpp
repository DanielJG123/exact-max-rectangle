// General position (issue #3, spec/01 D1, spec/03 3.27): the input check, and a helper for the
// one common degeneracy that changes nothing.
//
// The paper assumes general position, and so does this library: no three vertices of the
// polygon are collinear. pedestrian-ray-shooting rejects three consecutive collinear vertices
// when the polygon is built; collinear vertices that are not consecutive (four corners of a
// floor plan on one wall line, say) would reach the solvers. Every entry point of largest.hpp
// therefore checks the whole polygon first and throws GeneralPositionError, naming a collinear
// triple, rather than risk a silent wrong answer or an obscure failure deep inside.
//
// without_straight_angles(ring) removes vertices that lie on the segment between their
// neighbours (a straight angle): they add nothing to the polygon as a set, so the largest
// rectangle is the same. Collinear vertices that are not consecutive cannot be removed this way.
#pragma once

#include "prs/geometry.hpp"
#include "prs/polygon.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace choi {

class GeneralPositionError : public std::invalid_argument {
   public:
    explicit GeneralPositionError(const std::string& what) : std::invalid_argument("choi: " + what) {}
};

// Three collinear vertices of P (indices in the caller's ring, increasing), if any. For each
// vertex i, the directions to the later vertices are sorted by angle modulo pi with exact
// cross products; two equal neighbours in that order are collinear with i. O(n^2 log n).
inline std::optional<std::array<int, 3>> collinear_triple(const prs::SimplePolygon& P) {
    const int n = P.size();
    struct Dir {
        prs::Rational dx, dy;
        int j;
    };
    for (int i = 0; i < n; ++i) {
        std::vector<Dir> d;
        for (int j = i + 1; j < n; ++j) {
            prs::Rational dx = P.vertex(j).x - P.vertex(i).x, dy = P.vertex(j).y - P.vertex(i).y;
            if (dy < 0 || (dy == 0 && dx < 0)) dx = -dx, dy = -dy;  // into [0, pi)
            d.push_back({dx, dy, j});
        }
        // An explicit Rational: an auto return would be a gmpxx expression over temporaries.
        auto cross = [](const Dir& a, const Dir& b) -> prs::Rational { return a.dx * b.dy - a.dy * b.dx; };
        std::sort(d.begin(), d.end(), [&](const Dir& a, const Dir& b) { return sgn(cross(a, b)) > 0; });
        for (size_t k = 1; k < d.size(); ++k)
            if (sgn(cross(d[k - 1], d[k])) == 0) {
                std::array<int, 3> t{P.input_index(i), P.input_index(d[k - 1].j), P.input_index(d[k].j)};
                std::sort(t.begin(), t.end());
                return t;
            }
    }
    return std::nullopt;
}

// Issue #3, stage 0: within an AllowCollinearScope (this thread), require_general_position
// accepts every polygon, so that the solvers can be run on collinear input for the
// experiments. Results there are not yet validated; the default is the check.
inline bool& allow_collinear_flag() {
    thread_local bool on = false;
    return on;
}
class AllowCollinearScope {
   public:
    AllowCollinearScope() : was_(allow_collinear_flag()) { allow_collinear_flag() = true; }
    ~AllowCollinearScope() { allow_collinear_flag() = was_; }
    AllowCollinearScope(const AllowCollinearScope&) = delete;
    AllowCollinearScope& operator=(const AllowCollinearScope&) = delete;

   private:
    bool was_;
};

// Throws GeneralPositionError if three vertices of P are collinear (unless an
// AllowCollinearScope is active).
inline void require_general_position(const prs::SimplePolygon& P) {
    if (allow_collinear_flag()) return;
    if (const auto t = collinear_triple(P))
        throw GeneralPositionError("vertices " + std::to_string((*t)[0]) + ", " + std::to_string((*t)[1]) + " and " +
                                   std::to_string((*t)[2]) +
                                   " are collinear; the solver requires general position (no three collinear vertices)");
}

// The ring without its straight-angle vertices: vertices strictly between their two
// neighbours on a line, removed until none is left. Other degeneracies are left for the
// polygon's own checks.
inline std::vector<prs::Point> without_straight_angles(std::vector<prs::Point> ring) {
    if (ring.size() >= 2 && ring.front() == ring.back()) ring.pop_back();  // closing duplicate
    for (bool changed = true; changed && ring.size() > 3;) {
        changed = false;
        for (size_t i = 0; i < ring.size() && ring.size() > 3; ++i) {
            const auto& a = ring[(i + ring.size() - 1) % ring.size()];
            const auto& b = ring[i];
            const auto& c = ring[(i + 1) % ring.size()];
            if (prs::orient(a, c, b) == 0 && prs::strictly_between(a, c, b)) {
                ring.erase(ring.begin() + static_cast<long>(i));
                changed = true;
                break;
            }
        }
    }
    return ring;
}

}  // namespace choi
