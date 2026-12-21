// Experiment (issues #152, #165): how much faster the pruned solver is when it starts from a
// lower bound on the largest area, as a certified incumbent from a fast heuristic would give.
//
//   experiment_lower_bound <rings file> <areas csv> [fraction ...]
//
// <areas csv> has a header with columns "case" and "area" (the largest area, as a decimal,
// e.g. a release summary.csv; the first row per case is used). For each polygon with a known
// area, largest(P, stats, 1, bound) runs with no bound and then with bound = fraction x area,
// rounded down (default fractions 0.9 0.99 0.999999). The bound must not exceed the true
// largest area: the decimal area is first lowered by 1e-6 relative, more than its rounding.
// Every run must give the same area as the run without a bound.
//
// Output, CSV: case,n,reflex,fraction,seconds,setup_s,a_to_e_s,f_generate_s,f_evaluate_s,
//              f_evaluated,f_pruned,area,same_area
#include "choi/largest.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> out;
    std::stringstream ss(line);
    std::string f;
    while (std::getline(ss, f, ',')) out.push_back(f);
    return out;
}

// A decimal string such as "588.927273" or "3.07992582755768e-06", through a double: its
// relative error (about 1e-16) is far inside the 1e-6 margin taken below.
choi::Rational decimal(const std::string& s) {
    char* end = nullptr;
    const double x = std::strtod(s.c_str(), &end);
    if (end == s.c_str()) throw std::invalid_argument("experiment_lower_bound: not a number: " + s);
    return choi::Rational(x);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: experiment_lower_bound <rings file> <areas csv> [fraction ...]\n");
        return 2;
    }
    std::vector<std::string> fractions(argv + 3, argv + argc);
    if (fractions.empty()) fractions = {"0.9", "0.99", "0.999999"};
    std::map<std::string, choi::Rational> areas;
    {
        std::ifstream in(argv[2]);
        std::string line;
        std::getline(in, line);
        const auto head = split(line);
        int ci = -1, ai = -1;
        for (size_t i = 0; i < head.size(); ++i) {
            if (head[i] == "case") ci = static_cast<int>(i);
            if (head[i] == "area") ai = static_cast<int>(i);
        }
        if (ci < 0 || ai < 0) {
            std::fprintf(stderr, "areas csv needs columns case and area\n");
            return 2;
        }
        while (std::getline(in, line)) {
            const auto f = split(line);
            if (static_cast<int>(f.size()) <= std::max(ci, ai) || f[ai].empty() || areas.count(f[ci])) continue;
            areas.emplace(f[ci], decimal(f[ai]));
        }
    }
    std::FILE* f = std::fopen(argv[1], "r");
    if (!f) return 2;
    std::printf("case,n,reflex,fraction,seconds,setup_s,a_to_e_s,f_generate_s,f_evaluate_s,f_evaluated,f_pruned,area,same_area\n");
    static char buf[1 << 20];
    std::string name;
    while (std::fgets(buf, sizeof buf, f)) {
        const std::string line(buf);
        if (line.rfind("POLYGON ", 0) == 0) {
            name = line.substr(8);
            while (!name.empty() && (name.back() == '\n' || name.back() == '\r')) name.pop_back();
            continue;
        }
        if (line.rfind("RING", 0) != 0 || !areas.count(name)) continue;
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
            const choi::Rational safe = areas.at(name) * choi::Rational(999999, 1000000);
            std::optional<choi::RealRoot> base;
            for (size_t run = 0; run <= fractions.size(); ++run) {
                std::optional<choi::RealRoot> bound;
                if (run > 0) bound = choi::RealRoot(safe * decimal(fractions[run - 1]));
                choi::RealRoot::clear_memos_for_profiling();
                choi::FieldValue::clear_thread_cache();
                choi::LargestStats st;
                const auto t0 = std::chrono::steady_clock::now();
                const auto r = choi::largest(P, &st, 1, bound ? &*bound : nullptr);
                const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (!r) {
                    std::printf("%s,%d,%d,%s,%.6f,,,,,,,none,0\n", name.c_str(), P.size(), k,
                                run ? fractions[run - 1].c_str() : "none", s);
                    continue;
                }
                if (!base) base = r->area;
                std::printf("%s,%d,%d,%s,%.6f,%.6f,%.6f,%.6f,%.6f,%ld,%ld,%.9f,%d\n", name.c_str(), P.size(), k,
                            run ? fractions[run - 1].c_str() : "none", s, st.setup_seconds, st.a_to_e_seconds,
                            st.f_generate_seconds, st.f_evaluate_seconds, st.f_evaluated, st.f_pruned, r->area.approx(),
                            r->area == *base ? 1 : 0);
                std::fflush(stdout);
            }
        } catch (const std::exception& e) {
            std::fprintf(stderr, "%s: %s\n", name.c_str(), e.what());
        }
    }
    std::fclose(f);
    return 0;
}
