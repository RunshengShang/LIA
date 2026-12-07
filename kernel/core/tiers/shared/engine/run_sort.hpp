#pragma once
namespace lia_run_sort {
inline uint64_t coordinate(int diagonal, int start) {
    return (uint64_t(uint32_t(diagonal) ^ 0x80000000u) << 32) | uint32_t(start);
}
// All callers merge overlapping intervals, including equal starts. Endpoint
// order inside an equal start has no effect on the union or its support.
template <class Row, class Key> void partition(Row* rows, size_t n, int shift, Key key) {
    if (n < 128) {
        std::sort(rows, rows + n, [&](const Row& a, const Row& b) { return key(a) < key(b); });
        return;
    }
    std::array<size_t, 256> counts{};
    for (size_t i = 0; i < n; ++i)
        ++counts[(key(rows[i]) >> shift) & 255];
    std::array<size_t, 256> next;
    size_t start = 0;
    for (unsigned b = 0; b < 256; ++b) {
        next[b] = start;
        start += counts[b];
        if (counts[b] == n) {
            if (shift)
                partition(rows, n, shift - 8, key);
            return;
        }
    }
    start = 0;
    for (unsigned b = 0; b < 256; ++b) {
        size_t end = start + counts[b];
        while (next[b] < end) {
            auto dest = (key(rows[next[b]]) >> shift) & 255;
            if (dest == b)
                ++next[b];
            else
                std::swap(rows[next[b]], rows[next[dest]++]);
        }
        start = end;
    }
    if (shift) {
        start = 0;
        for (auto count : counts) {
            if (count > 1)
                partition(rows + start, count, shift - 8, key);
            start += count;
        }
    }
}
template <class Rows, class Key> void sort(Rows& rows, Key key) {
    if (rows.size() > 1)
        partition(rows.data(), rows.size(), 56, key);
}

// A run with the same diagonal and start as another contributes only its
// maximum end to both the union and the longest constituent. Eviction merely
// leaves extra records for the normal sort/merge.
template <class Row> class Starts {
    std::vector<Row>& rows;
    std::vector<uint32_t> slots;

  public:
    explicit Starts(std::vector<Row>& dest) : rows(dest) {
    }
    void add(int diagonal, int start, int end) {
        if (rows.size() >= 1024 && rows.size() < UINT32_MAX) {
            if (slots.empty())
                slots.assign(16384, 0);
            uint64_t h = uint64_t(uint32_t(diagonal)) * UINT64_C(0x9e3779b97f4a7c15) +
                         uint64_t(uint32_t(start)) * UINT64_C(0xbf58476d1ce4e5b9);
            auto& slot = slots[h >> 50];
            if (slot) {
                auto& [d, x, e] = rows[slot - 1];
                if (d == diagonal && x == start) {
                    e = std::max(e, end);
                    return;
                }
            }
            slot = uint32_t(rows.size() + 1);
        }
        rows.push_back({diagonal, start, end});
    }
};
}  // namespace lia_run_sort
