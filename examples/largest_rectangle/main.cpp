// A runnable maximum-rectangle example (issue #79). It solves and prints the largest
// rectangle for a known 4x3 rectangle and for a small concave floor plan, shows how rejected
// input and a missing result are handled, and writes the last solved polygon and rectangle as
// plain floats for the optional plot.py. It is built as a standalone CMake consumer of an
// installed choi_exact package, like tests/package_consumer; see README.md for the build and
// run instructions.
#include <choi/largest.hpp>

#include <fstream>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

namespace {

// Solves `ring` and prints the result, or why the input was rejected. Returns the rectangle
// for accepted input, or nullopt for a missing result or rejected input. With `plot`, the
// polygon and rectangle are also written to `plot_path` as plain floats for plot.py.
std::optional<choi::Rectangle> solve(const std::string& name, const std::vector<prs::Point>& ring,
                                     const std::string& plot_path, bool plot) {
    std::cout << "== " << name << " ==\n";
    try {
        const prs::SimplePolygon P(ring);
        const std::optional<choi::Rectangle> r = choi::largest_rectangle(P);
        if (!r) {
            // The input is valid, but the polygon contains none of the solver's rectangle
            // types (A to F): there is no result. The caller decides what to do instead.
            std::cout << "no largest rectangle (the polygon contains none of the solver's types)\n";
            return std::nullopt;
        }
        std::cout << "type  " << r->type << "\n";
        // The area is an exact real algebraic number; approx() is a double enclosure, printed
        // only for display. The known case is additionally checked exactly below.
        std::cout << "area  " << r->area.approx();
        if (r->area == choi::RealRoot(choi::Rational(12))) std::cout << "  (exactly 12)";
        std::cout << "\n";
        // Exact corners, counterclockwise, in the polygon's coordinates; the printed numbers
        // are the double approximations of the exact values.
        for (int i = 0; i < 4; ++i)
            std::cout << "corner " << i << "  (" << r->corners[i].first.approx() << ", "
                      << r->corners[i].second.approx() << ")\n";
        if (plot) {
            std::ofstream f(plot_path);
            for (int i = 0; i < P.size(); ++i)
                f << "polygon " << P.vertex(i).x.get_d() << " " << P.vertex(i).y.get_d() << "\n";
            for (int i = 0; i < 4; ++i)
                f << "rectangle " << r->corners[i].first.approx() << " " << r->corners[i].second.approx() << "\n";
            std::cout << "wrote " << plot_path << " for plot.py\n";
        }
        return r;
    } catch (const choi::GeneralPositionError& e) {
        // Three non-consecutive collinear vertices: the solvers assume general position. (An
        // AllowCollinearScope on the calling thread disables the check for experiments;
        // results are then not validated.)
        std::cout << "rejected: " << e.what() << "\n";
        return std::nullopt;
    } catch (const prs::InputError& e) {
        // The ring is not a valid simple polygon (for example degenerate or self-intersecting).
        std::cout << "rejected: " << e.what() << "\n";
        return std::nullopt;
    } catch (const std::exception& e) {
        std::cout << "rejected: " << e.what() << "\n";
        return std::nullopt;
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string plot_path = argc > 1 ? argv[1] : "largest_rectangle_plot.txt";
    bool known_case_ok = false;

    std::cout << "1) a known case: the largest rectangle in a 4x3 rectangle is the polygon itself\n";
    if (const auto r = solve("4x3 rectangle (exact area 12)", std::vector<prs::Point>{{0, 0}, {4, 0}, {4, 3}, {0, 3}},
                             plot_path, false)) {
        known_case_ok = r->area == choi::RealRoot(choi::Rational(12));
        std::cout << (known_case_ok ? "exact check: the area equals 12\n" : "exact check: the area is not 12\n");
    }

    std::cout << "2) a small concave floor plan, no three collinear vertices\n";
    solve("L-shaped floor plan", std::vector<prs::Point>{{0, 0}, {5, 0}, {5, 2}, {2, 2}, {2, 5}, {0, 5}},
          plot_path, true);

    std::cout << "3) rejected input: a degenerate self-intersecting ring (zero area)\n";
    solve("bowtie (rejected)", std::vector<prs::Point>{{0, 0}, {4, 0}, {0, 3}, {4, 3}}, plot_path, false);

    std::cout << "4) rejected input: three non-consecutive collinear vertices\n";
    solve("collinear triple (rejected)",
          std::vector<prs::Point>{{0, 0}, {6, 0}, {6, 4}, {4, 4}, {4, 2}, {2, 2}, {2, 6}, {0, 6}}, plot_path, false);

    return known_case_ok ? 0 : 1;
}