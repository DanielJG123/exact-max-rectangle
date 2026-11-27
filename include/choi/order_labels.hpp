// Order labels for the nodes of a balanced search tree kept in list order (the tree T of
// Lemma 12, whose order is the order along the staircase, not a key of the nodes).
//
// List labelling as in Bender, Cole, Demaine, Farach-Colton and Zito, "Two simplified
// algorithms for maintaining order in a list" (ESA 2002): labels are integers in
// (0, 2^bits). A node inserted between p and s takes the middle of their gap. When there is
// none, the smallest aligned label range of size 2^i containing p's label whose density,
// counting the new node, is at most (3/4)^i (at most (4/3)^i nodes) is relabelled evenly.
// That costs O(log n) amortized relabels per insertion, and labels compare as machine
// integers. With bits = 62 up to about 5 * 10^7 nodes fit.
//
// `Set` is a std::set of N* ordered by N::label. The labels of nodes in the set are changed
// in place; the relabelling keeps their relative order, so the set stays valid.
#pragma once

#include <iterator>
#include <stdexcept>
#include <vector>

namespace choi {

using OrderLabel = unsigned long long;

// Insert x into T between p and s (consecutive in T; either may be null for an end).
// Returns the number of other nodes relabelled. Throws std::length_error when the label
// space is exhausted.
template <class Set, class N>
long insert_labelled(Set& T, N* p, N* s, N* x, int bits = 62) {
    const OrderLabel end = OrderLabel(1) << bits;
    const OrderLabel lo = p ? p->label : 0, hi = s ? s->label : end;
    if (hi - lo >= 2) {
        x->label = lo + (hi - lo) / 2;
        T.insert(x);
        return 0;
    }
    const OrderLabel key = p ? p->label : 0;
    const auto at_p = p ? T.find(p) : T.end();
    double limit = 1;
    for (int i = 1; i <= bits; ++i) {
        limit *= 4.0 / 3.0;
        const OrderLabel size = OrderLabel(1) << i, base = key & ~(size - 1);
        std::vector<N*> left, right;
        if (p)
            for (auto it = at_p;; --it) {
                if ((*it)->label < base) break;
                left.push_back(*it);
                if (it == T.begin()) break;
            }
        for (auto it = p ? std::next(at_p) : T.begin(); it != T.end() && (*it)->label < base + size; ++it)
            right.push_back(*it);
        const size_t count = left.size() + right.size() + 1;
        if (static_cast<double>(count) > limit) continue;  // too dense: try the enclosing range
        std::vector<N*> block(left.rbegin(), left.rend());
        block.push_back(x);
        block.insert(block.end(), right.begin(), right.end());
        const OrderLabel step = size / static_cast<OrderLabel>(count + 1);  // >= 1: count < 2^i
        for (size_t k = 0; k < block.size(); ++k) block[k]->label = base + static_cast<OrderLabel>(k + 1) * step;
        T.insert(x);
        return static_cast<long>(count - 1);
    }
    throw std::length_error("choi: order labels exhausted");
}

}  // namespace choi
