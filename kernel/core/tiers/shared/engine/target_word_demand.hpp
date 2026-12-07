#pragma once
// A negative bit excludes a seed from all sampled queries. On a partial
// roster, queries with any uncovered key can still use the complete scan.
struct TargetWordDemand {
    std::vector<uint64_t> slots;
    unsigned shift = 0;
    double occupancy = 1;
    bool complete = false;
    uint32_t slot(uint32_t k) const {
        return (k * 2654435761u) >> shift;
    }
    bool has(uint32_t k) const {
        auto h = slot(k);
        return slots[h >> 6] & (uint64_t(1) << (h & 63));
    }
    template <class Length, class Collect>
    void train(size_t count, Length length, Collect collect) {
        if (count < 16)
            return;
        std::vector<size_t> order(count);
        std::iota(order.begin(), order.end(), size_t(0));
        std::stable_sort(order.begin(), order.end(),
                         [&](size_t a, size_t b) { return length(a) < length(b); });
        size_t records = 0, bytes = 0;
        for (auto i : order) {
            size_t n = length(i);
            if (n > (4u << 20) || n + bytes > (64u << 20))
                break;
            bytes += n;
            ++records;
        }
        if (records < 16)
            return;
        unsigned bits = 17;
        while (bits < 24 && (size_t(1) << bits) < bytes * 2)
            ++bits;
        slots.assign(size_t(1) << (bits - 6), 0);
        shift = 32 - bits;
        for (size_t j = 0; j < records; ++j)
            collect(order[j], [&](uint32_t k) {
                auto h = slot(k);
                slots[h >> 6] |= uint64_t(1) << (h & 63);
            });
        size_t set = 0;
        for (auto word : slots)
            set += __builtin_popcountll(word);
        occupancy = double(set) / double(slots.size() * 64);
        complete = records == count;
    }
};
