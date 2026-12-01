// A runnable maximum-rectangle example (issue #79). It solves and prints the largest
// rectangle for a known 4x3 rectangle, a small concave floor plan, and a concave polygon with
// three non-consecutive collinear vertices; shows how rejected input and a missing result are
// handled; and writes the L-shaped floor plan and rectangle as plain floats for the optional
// plot.py. It is built as a standalone CMake consumer of an installed choi_exact package, like
// tests/package_consumer; see README.md for the build and run instructions.
//
// The program exits 0 only when all three supported examples succeed (the known case with its
// exact area check, and the concave case with its plot file written cleanly) and both
// rejection demos are rejected as expected.
#include <choi/largest.hpp>

#include <fstream>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

namespace {

// Runs `ring` and prints the result. With `expect_rejection` false the polygon must solve: a
// solver exception or a missing result is an unexpected failure, reported and returning
// false; the rectangle is copied to `out` on success. With it true the input must be
// rejected: a caught exception is the expected outcome (printed, returning true), while an
// accepted input is the failure. With `plot`, the polygon and rectangle are also written to
// `plot_path` as plain floats for plot.py; a write failure fails the run.
bool solve(const std::string& name, const std::vector<prs::Point>& ring, const std::string& plot_path, bool plot,
           bool expect_rejection, choi::Rectangle* out = nullptr) {
    std::cout << "== " << name << " ==\n";
    try {
        const prs::SimplePolygon P(ring);
        const std::optional<choi::Rectangle> r = choi::largest_rectangle(P);
        if (expect_rejection) {
            std::cout << "unexpected: the input was accepted, a rejection was expected\n";
            return false;
        }
        if (!r) {
            // The input is valid, but the polygon contains none of the solver's rectangle
            // types (A to F): there is no result. For the supported examples this fails.
            std::cout << "unexpected: no largest rectangle (the polygon contains none of the solver's types)\n";
            return false;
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
            f.close();  // check after flushing, so a buffered close failure is caught too
            if (!f) {
                std::cout << "unexpected: could not write " << plot_path << "\n";
                return false;
            }
            std::cout << "wrote " << plot_path << " for plot.py\n";
        }
        if (out) *out = *r;
        return true;
    } catch (const choi::GeneralPositionError& e) {
        // Explicit general-position check (require_general_position); the public solvers in
        // largest.hpp accept non-consecutive collinear vertices directly.
        std::cout << (expect_rejection ? "rejected as expected: " : "unexpected rejection: ") << e.what() << "\n";
        return expect_rejection;
    } catch (const prs::InputError& e) {
        // The ring is not a valid simple polygon (for example degenerate or self-intersecting).
        std::cout << (expect_rejection ? "rejected as expected: " : "unexpected rejection: ") << e.what() << "\n";
        return expect_rejection;
    } catch (const prs::DegenerateInput& e) {
        // Three consecutive collinear vertices (180-degree straight angle): strip them with
        // choi::without_straight_angles(ring) before constructing prs::SimplePolygon.
        std::cout << (expect_rejection ? "rejected as expected: " : "unexpected rejection: ") << e.what() << "\n";
        return expect_rejection;
    } catch (const std::exception& e) {
        // Only InputError, DegenerateInput, and GeneralPositionError are expected input
        // rejections; any other exception (an internal solver error, say) is always an
        // unexpected failure.
        std::cout << "unexpected rejection: " << e.what() << "\n";
        return false;
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string plot_path = argc > 1 ? argv[1] : "largest_rectangle_plot.txt";
    bool ok = true;

    std::cout << "1) a known case: the largest rectangle in a 4x3 rectangle is the polygon itself\n";
    {
        choi::Rectangle r;
        if (solve("4x3 rectangle (exact area 12)", std::vector<prs::Point>{{0, 0}, {4, 0}, {4, 3}, {0, 3}}, plot_path,
                  false, false, &r)) {
            ok = r.area == choi::RealRoot(choi::Rational(12));
            std::cout << (ok ? "exact check: the area equals 12\n" : "exact check: the area is not 12\n");
        } else {
            ok = false;
        }
    }

    std::cout << "2) a small concave floor plan, no three collinear vertices\n";
    ok = solve("L-shaped floor plan", std::vector<prs::Point>{{0, 0}, {5, 0}, {5, 2}, {2, 2}, {2, 5}, {0, 5}},
               plot_path, true, false) &&
         ok;

    std::cout << "3) a concave polygon with three non-consecutive collinear vertices (supported directly)\n";
    ok = solve("collinear triple (accepted)",
               std::vector<prs::Point>{{0, 0}, {6, 0}, {6, 4}, {4, 4}, {4, 2}, {2, 2}, {2, 6}, {0, 6}}, plot_path, false,
               false) &&
         ok;

    std::cout << "4) rejected input: a degenerate self-intersecting ring (zero area)\n";
    ok = solve("bowtie (rejected)", std::vector<prs::Point>{{0, 0}, {4, 0}, {0, 3}, {4, 3}}, plot_path, false, true) &&
         ok;

    std::cout << "5) rejected input: three consecutive collinear vertices (180-degree straight angle)\n";
    ok = solve("straight angle (rejected)", std::vector<prs::Point>{{0, 0}, {2, 0}, {4, 0}, {4, 3}, {0, 3}}, plot_path,
               false, true) &&
         ok;

    return ok ? 0 : 1;
}