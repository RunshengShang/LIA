#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace lia_distinct_anchors {
template <class Cigar> std::string_view literal(const Cigar& cigar) {
    if constexpr (std::is_convertible_v<const Cigar&, std::string_view>)
        return cigar;
    else
        return cigar.encoded_bytes();
}
template <class Path> bool same(const Path& a, const Path& b) {
    return a.qs == b.qs && a.qe == b.qe && a.ts == b.ts && a.te == b.te && a.reverse == b.reverse &&
           literal(a.cigar) == literal(b.cigar);
}
template <class Path> uint64_t location(const Path& p) {
    uint64_t h = uint64_t(p.qs) * 0x9e3779b185ebca87ULL + uint64_t(p.ts);
    h = (h ^ (h >> 29)) * 0xc2b2ae3d27d4eb4fULL + uint64_t(p.qe);
    h = (h ^ (h >> 31)) * 0x165667b19e3779f9ULL + uint64_t(p.te) * 2 + p.reverse;
    return h ^ (h >> 33);
}
// Equal-scoring copies of an anchor can veto a reciprocal join. Eliminate
// copies before looking for a neighbour. Entries refer to the compacted
// prefix. An evicted entry can only cause a missed duplicate.
template <class Paths> size_t collapse(Paths& paths) {
    const size_t count = paths.size();
    if (count < 2)
        return 0;
    size_t bins = 1;
    while (bins < count && bins < 131072)
        bins *= 2;
    std::vector<std::array<size_t, 2>> recent(bins, {SIZE_MAX, SIZE_MAX});
    size_t kept = 0;
    for (size_t i = 0; i < count; ++i) {
        auto& path = paths[i];
        auto& bucket = recent[location(path) & (bins - 1)];
        if ((bucket[0] != SIZE_MAX && same(paths[bucket[0]], path)) ||
            (bucket[1] != SIZE_MAX && same(paths[bucket[1]], path)))
            continue;
        if (i != kept)
            paths[kept] = std::move(path);
        bucket[1] = bucket[0];
        bucket[0] = kept++;
    }
    paths.resize(kept);
    return count - kept;
}
}  // namespace lia_distinct_anchors
