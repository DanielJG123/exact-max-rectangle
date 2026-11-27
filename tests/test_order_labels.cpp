// The order labels of the staircase tree (order_labels.hpp) against a plain list.
//
// Random insertions (at random positions, and runs at one position, the case that exhausts
// gaps fastest) and deletions, with 62-bit labels and with 20-bit labels so that the
// relabelling runs often. After every operation the set's order must equal the list's, and
// labels must be strictly increasing in (0, 2^bits). The test also reports relabels per
// insertion, which list labelling keeps at O(log n) amortized.
#include "choi/order_labels.hpp"

#include <cmath>
#include <iostream>
#include <list>
#include <random>
#include <set>

struct N {
    choi::OrderLabel label = 0;
    int id = 0;
};
struct Less {
    bool operator()(const N* a, const N* b) const { return a->label < b->label; }
};

static long failures = 0;

static void run(int bits, int ops, unsigned seed, int max_size) {
    std::mt19937 g(seed);
    std::set<N*, Less> T;
    std::list<N*> L;  // reference order
    std::vector<N*> owned;
    long relabelled = 0, inserts = 0;
    int next_id = 0;
    for (int op = 0; op < ops && failures < 10; ++op) {
        const bool insert = L.empty() || (static_cast<int>(L.size()) < max_size && g() % 3 != 0);
        if (insert) {
            // A run of up to 30 insertions at one position, or a single one at a random place.
            const size_t pos = L.empty() ? 0 : g() % (L.size() + 1);
            const int run_len = g() % 4 == 0 ? 1 + static_cast<int>(g() % 30) : 1;
            auto it = std::next(L.begin(), static_cast<long>(pos));
            for (int r = 0; r < run_len && static_cast<int>(L.size()) < max_size; ++r) {
                N* p = it == L.begin() ? nullptr : *std::prev(it);
                N* s = it == L.end() ? nullptr : *it;
                N* x = new N{0, next_id++};
                owned.push_back(x);
                relabelled += choi::insert_labelled(T, p, s, x, bits);
                ++inserts;
                L.insert(it, x);  // x goes before `it`, after p: the next run element follows x
            }
        } else {
            auto it = std::next(L.begin(), static_cast<long>(g() % L.size()));
            T.erase(*it);
            L.erase(it);
        }
        // Order and label range.
        bool ok = T.size() == L.size();
        auto a = T.begin();
        auto b = L.begin();
        choi::OrderLabel prev = 0;
        for (; ok && a != T.end(); ++a, ++b) {
            ok = *a == *b && (*a)->label > prev && (*a)->label < (choi::OrderLabel(1) << bits);
            prev = (*a)->label;
        }
        if (!ok && ++failures <= 10)
            std::cerr << "FAILED: bits " << bits << " seed " << seed << " after operation " << op << "\n";
    }
    std::cout << "bits " << bits << ", seed " << seed << ": " << inserts << " insertions, final size " << L.size()
              << ", relabelled " << relabelled << " (" << static_cast<double>(relabelled) / static_cast<double>(inserts)
              << " per insertion)\n";
    for (N* x : owned) delete x;
}

int main() {
    for (unsigned seed = 1; seed <= 3; ++seed) {
        run(62, 20000, seed, 2000);
        run(20, 20000, seed, 250);  // 20 bits hold at most (4/3)^20, about 315, nodes
    }
    // Exhaustion is reported, not silent: 4 bits hold at most (4/3)^4 (about 3) nodes.
    {
        std::set<N*, Less> T;
        std::vector<N> v(5);
        bool threw = false;
        try {
            N* prev = nullptr;
            for (auto& x : v) {
                choi::insert_labelled(T, prev, static_cast<N*>(nullptr), &x, 4);
                prev = &x;
            }
        } catch (const std::length_error&) {
            threw = true;
        }
        if (!threw && ++failures) std::cerr << "FAILED: exhausted labels were not reported\n";
    }
    std::cout << "test_order_labels: " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
