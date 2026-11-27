// Profile the assembly on the ring file written by compare_projectmir_results.py.
// Usage: experiment_assembly rings.txt [both|incremental|recompute] [type] [polygon]
#include "choi/largest.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {

using Ring = std::vector<std::pair<double, double>>;

struct Row {
    double seconds = 0;
    choi::SweepStats sweep;
    size_t maxima = 0;
};

struct Profile {
    std::map<std::string, Row> rows;
    double seconds = 0;
    double setup = 0;
    size_t polygons = 0;
};

std::vector<std::pair<std::string, Ring>> read_rings(const char* path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open ring file");
    std::vector<std::pair<std::string, Ring>> rings;
    std::string name, line;
    while (std::getline(file, line)) {
        if (line.rfind("POLYGON ", 0) == 0) {
            name = line.substr(8);
        } else if (line.rfind("RING ", 0) == 0) {
            std::istringstream coordinates(line.substr(5));
            Ring ring;
            double x, y;
            while (coordinates >> x) {
                if (!(coordinates >> y)) throw std::runtime_error("incomplete point in " + name);
                ring.emplace_back(x, y);
            }
            if (!coordinates.eof() || ring.size() < 3) throw std::runtime_error("invalid ring in " + name);
            rings.emplace_back(name, std::move(ring));
        }
    }
    return rings;
}

template <class Solver>
void run_type(const choi::EventMap& map, int u, bool recompute, const std::string& type, Row& row,
              std::map<std::string, choi::RealRoot>& best) {
    const choi::SweepTimer timer(&row.seconds);
    const Solver solver(map, u, recompute, &row.sweep);
    row.maxima += solver.maxima().size();
    for (const auto& m : solver.maxima()) choi::keep_best(best, type, m.area);
}

void profile_polygon(const prs::SimplePolygon& P, bool recompute, const std::string& only, Profile& profile) {
    auto run = [&](const char* type) { return only.empty() || only == type; };
    std::map<std::string, choi::RealRoot> best;
    if (run("A") || run("F")) {
        const auto shooter = [&] {
            const choi::SweepTimer setup(&profile.setup);
            prs::Options opt;
            opt.check_simple = false;
            return prs::RayShooter(P.vertices(), opt);
        }();
        if (run("A")) {
            auto& row = profile.rows["A"];
            const choi::SweepTimer timer(&row.seconds);
            const auto result = choi::type_a(shooter);
            row.sweep.generated += result.pairs;
            row.maxima += result.squares.size();
            if (result.best) choi::keep_best(best, "A", choi::RealRoot(*result.best));
        }
        if (run("F")) {
            auto& row = profile.rows["F"];
            const choi::SweepTimer timer(&row.seconds);
            choi::TypeF solver(shooter);
            const auto maxima = solver.run(&row.sweep);
            const auto& s = solver.stats();
            ++row.sweep.rotations;
            row.sweep.events += s.case1_events + s.case2_events;
            row.sweep.generated += s.ds;
            row.maxima += maxima.size();
            for (const auto& m : maxima) choi::keep_best(best, "F", m.area);
        }
    }
    if (only == "A" || only == "F") return;
    const auto mirror = [&] {
        const choi::SweepTimer setup(&profile.setup);
        return choi::Mirror(P);
    }();
    for (const auto* Q : {&P, &mirror.polygon()}) {
        const bool mirrored = Q != &P;
        if (mirrored && !(run("B2") || run("B3") || run("C"))) continue;
        const auto map = [&] {
            const choi::SweepTimer setup(&profile.setup);
            return choi::EventMap(*Q);
        }();
        for (int u = 0; u < Q->size(); ++u) {
            if (!Q->is_reflex(u) || !choi::DoubleStaircase::tangent_range(*Q, u)) continue;
            if (!mirrored) {
                if (run("B1")) run_type<choi::TypeB1>(map, u, recompute, "B1", profile.rows["B1"], best);
                if (run("D")) run_type<choi::TypeD>(map, u, recompute, "D", profile.rows["D"], best);
                if (run("E")) run_type<choi::TypeE>(map, u, recompute, "E", profile.rows["E"], best);
            }
            if (run("B2")) run_type<choi::TypeB2>(map, u, recompute, "B2", profile.rows[mirrored ? "B2 mirror" : "B2"], best);
            if (run("B3")) run_type<choi::TypeB3>(map, u, recompute, "B3", profile.rows[mirrored ? "B3 mirror" : "B3"], best);
            if (run("C")) run_type<choi::TypeC>(map, u, recompute, "C", profile.rows[mirrored ? "C mirror" : "C"], best);
        }
    }
}

void print(const Profile& profile, bool recompute) {
    const char* mode = recompute ? "recompute" : "incremental";
    for (const auto& [type, row] : profile.rows) {
        const auto& s = row.sweep;
        std::cout << mode << ',' << type << ',' << row.seconds << ',' << s.rotations << ',' << s.events << ','
                  << s.generated << ',' << s.evaluations;
        for (const auto n : s.updates) std::cout << ',' << n;
        std::cout << ',' << s.anchor_fanout << ',' << s.root_calls << ',' << s.roots << ',' << row.maxima
                  << ',' << s.root_seconds << ',' << s.sign_seconds << ',' << s.maxima_seconds
                  << ',' << s.batches << ',' << s.peak_generated << ',' << s.scanned_steps << ',' << s.peak_scanned
                  << ',' << s.pair_attempts << ',' << s.peak_pairs << ',' << s.full_ray_scans
                  << ',' << s.full_other_scans << '\n';
    }
    std::cout << "# " << mode << " total " << profile.seconds << " s for " << profile.polygons
              << " polygons (" << profile.setup << " s shared setup)\n" << std::flush;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2 || argc > 5) return 2;
    const std::string mode = argc > 2 ? argv[2] : "both";
    const std::string only_type = argc > 3 ? argv[3] : "";
    const std::string only_polygon = argc > 4 ? argv[4] : "";
    const std::set<std::string> types{"", "A", "B1", "B2", "B3", "C", "D", "E", "F"};
    if ((mode != "both" && mode != "incremental" && mode != "recompute") || !types.count(only_type)) return 2;
    try {
        const auto rings = read_rings(argv[1]);
        std::cout << "mode,type,wall_s,rotations,events,generated,evaluations,low,right,pair,cut,fanout,"
                     "root_calls,roots,maxima,root_s,sign_s,maxima_s,batches,peak_families,scanned,peak_scanned,"
                     "pairs,peak_pairs,C_foot_edge_scans,C_other_scans\n"
                  << std::fixed << std::setprecision(4) << std::flush;
        for (bool recompute : {false, true}) {
            if ((mode == "incremental" && recompute) || (mode == "recompute" && !recompute)) continue;
            Profile profile;
            {
                const choi::SweepTimer timer(&profile.seconds);
                for (const auto& [name, ring] : rings) {
                    if (!only_polygon.empty() && name != only_polygon) continue;
                    try {
                        const prs::SimplePolygon P(ring);
                        profile_polygon(P, recompute, only_type, profile);
                        ++profile.polygons;
                    } catch (const std::exception& e) {
                        throw std::runtime_error(name + ": " + e.what());
                    }
                }
            }
            if (!profile.polygons) return 2;
            print(profile, recompute);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
