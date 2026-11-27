#pragma once

#include <algorithm>
#include <tuple>
#include <vector>

template <class Maxima, class Identify>
bool same_family_maxima(const Maxima& a, const Maxima& b, const Identify& id) {
    if (a.size() != b.size()) return false;
    auto key = [&](const auto& m) { return std::make_tuple(id(m), m.th, m.area, m.endpoint); };
    using Key = decltype(key(a.front()));
    std::vector<Key> first, second;
    first.reserve(a.size());
    second.reserve(b.size());
    for (const auto& m : a) first.push_back(key(m));
    for (const auto& m : b) second.push_back(key(m));
    std::sort(first.begin(), first.end());
    std::sort(second.begin(), second.end());
    return first == second;
}
