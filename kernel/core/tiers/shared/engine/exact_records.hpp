#pragma once
#include <engine/distinct_anchors.hpp>
#include <engine/source_fragments.hpp>
#include <cstdlib>
#include <limits>
#include <numeric>

namespace lia_exact_records {
// Compare the actual edit columns in runs. Packed and textual kernels both
// write =/X as M, and adjacent equal operations describe the same path.
template <class C> int compare(const C& a, const C& b) {
    if (lia_distinct_anchors::literal(a) == lia_distinct_anchors::literal(b))
        return 0;
    lia_fragments::Cursor x(a), y(b);
    while (x.op && x.op == y.op) {
        const int n = std::min(x.left, y.left);
        x.take(n);
        y.take(n);
    }
    return int(x.op) - int(y.op);
}
template <class Index, class Paths> size_t partition(Paths& paths, unsigned threads) {
    const size_t count = paths.size();
    size_t bins = 1;
    while (bins < count / 16 && bins < 65536)
        bins *= 2;
    auto bucket = [&](size_t i) { return lia_distinct_anchors::location(paths[i]) & (bins - 1); };
    std::vector<size_t> ends(bins);
    for (size_t i = 0; i < count; ++i)
        ++ends[bucket(i)];
    std::exclusive_scan(ends.begin(), ends.end(), ends.begin(), size_t(0));
    std::vector<Index> ids(count);
    for (size_t i = 0; i < count; ++i)
        ids[ends[bucket(i)]++] = Index(i);
    auto coords = [&](Index i) { return lia_fragments::box(paths[i]); };
    auto order = [&](Index a, Index b) {
        const auto left = coords(a), right = coords(b);
        return left == right ? a < b : left < right;
    };
    auto path_order = [&](Index a, Index b) {
        int v = compare(paths[a].cigar, paths[b].cigar);
        return v == 0 ? a < b : v < 0;
    };
    std::vector<uint64_t> drop((count + 63) / 64);
    constexpr size_t batch = 32;
    lia_elastic::chunks((bins + batch - 1) / batch, std::min(threads, 12u), [&](size_t chunk) {
        for (size_t b = chunk * batch; b < std::min(bins, (chunk + 1) * batch); ++b) {
            auto first = ids.begin() + (b ? ends[b - 1] : 0), last = ids.begin() + ends[b];
            std::sort(first, last, order);
            while (first != last) {
                auto group = first + 1;
                const auto key = coords(*first);
                while (group != last && coords(*group) == key)
                    ++group;
                if (group - first > 1) {
                    std::sort(first, group, path_order);
                    for (auto i = first + 1; i != group; ++i) {
                        if (compare(paths[*(i - 1)].cigar, paths[*i].cigar) == 0) {
                            __atomic_fetch_or(&drop[*i / 64], uint64_t(1) << (*i % 64),
                                              __ATOMIC_RELAXED);
                        }
                    }
                }
                first = group;
            }
        }
    });
    size_t removed = 0;
    for (auto bits : drop)
        removed += __builtin_popcountll(bits);
    if (!removed)
        return 0;
    size_t kept = 0;
    for (size_t i = 0; i < count; ++i)
        if (!(drop[i / 64] & (uint64_t(1) << (i % 64)))) {
            if (kept != i)
                paths[kept] = std::move(paths[i]);
            ++kept;
        }
    paths.resize(kept);
    return removed;
}
template <class Paths> size_t select(Paths& paths, unsigned threads = 1) {
    if (paths.size() < 2)
        return 0;
    if (const char* mode = std::getenv("LIA_EXACT_RECORDS"); mode && *mode == '0')
        return 0;
    if (paths.size() <= std::numeric_limits<uint32_t>::max())
        return partition<uint32_t>(paths, threads);
    return partition<size_t>(paths, threads);
}
}  // namespace lia_exact_records
