// Included inside standalone::chromosome before CoarseBuckets.
// Every negative filter result excludes a key absent from every selected query.
// Both target streams retain the original positions, strand and visit order.
struct QueryKeyFilter {
    static constexpr unsigned bits = 24;
    std::vector<uint64_t> words;
    static uint32_t slot(uint32_t k) {
        return (k * 2654435761u) >> (32 - bits);
    }
    void prepare() {
        words.resize(size_t(1) << (bits - 6));
    }
    void add(uint32_t k) {
        auto x = slot(k);
        words[x >> 6] |= uint64_t(1) << (x & 63);
    }
    bool has(uint32_t k) const {
        auto x = slot(k);
        return words[x >> 6] & (uint64_t(1) << (x & 63));
    }
};
struct FilteredTarget {
    struct Word {
        uint32_t key;
        int y;
    };
    const std::string* dna = nullptr;
    std::vector<Word> nt, aa;
};
inline std::array<FilteredTarget, 2> scaffold_streams;
// Set in each forked worker before it starts any strand or window threads.
inline bool use_scaffold_stream = false;
// A queried seed belongs to every scaffold group that registered its hash
// slot. Collisions add probes. All exact matching still happens downstream.
struct ScaffoldGroupKeys {
    static constexpr size_t count = 8;
    static constexpr unsigned bits = 20;
    std::vector<uint8_t> slots;
    void prepare() {
        slots.assign(size_t{1} << bits, 0);
    }
    static uint32_t slot(uint32_t k) {
        return (k * 2654435761u) >> (32 - bits);
    }
    void add(uint32_t key, unsigned group) {
        slots[slot(key)] |= uint8_t(1u << group);
    }
    uint8_t mask(uint32_t key) const {
        return slots[slot(key)];
    }
};
using ScaffoldGroupStreams = std::array<FilteredTarget, ScaffoldGroupKeys::count>;
inline std::array<ScaffoldGroupStreams, 2> group_streams;
inline unsigned active_group = 0;
inline void partition_stream(const FilteredTarget& source, ScaffoldGroupStreams& result,
                             const ScaffoldGroupKeys& nt, const ScaffoldGroupKeys& aa) {
    if (nt.slots.empty() || !source.dna)
        return;
    struct Counts {
        size_t nt = 0, aa = 0;
    };
    std::array<Counts, ScaffoldGroupKeys::count> counts{};
    auto each = [](uint8_t mask, const auto& visit) {
        while (mask) {
            unsigned g = __builtin_ctz(unsigned(mask));
            visit(g);
            mask = uint8_t(mask & (mask - 1));
        }
    };
    for (const auto& w : source.nt)
        each(nt.mask(w.key), [&](unsigned g) { ++counts[g].nt; });
    for (const auto& w : source.aa)
        each(aa.mask(w.key), [&](unsigned g) { ++counts[g].aa; });
    size_t remaining = (32u << 20) / sizeof(FilteredTarget::Word);
    uint8_t enabled = 0;
    for (unsigned g = 0; g < counts.size(); ++g) {
        const auto& cnt = counts[g];
        size_t n = cnt.nt + cnt.aa;
        if (n > remaining || n * 2 > source.nt.size() + source.aa.size())
            continue;
        auto& dest = result[g];
        dest.nt.reserve(cnt.nt);
        dest.aa.reserve(cnt.aa);
        dest.dna = source.dna;
        remaining -= n;
        enabled |= uint8_t(1u << g);
    }
    if (!enabled)
        return;
    for (const auto& w : source.nt)
        each(nt.mask(w.key) & enabled, [&](unsigned g) { result[g].nt.push_back(w); });
    for (const auto& w : source.aa)
        each(aa.mask(w.key) & enabled, [&](unsigned g) { result[g].aa.push_back(w); });
}

inline const FilteredTarget* stream_for(const std::string& s) {
    if (use_scaffold_stream)
        for (const auto& strand : group_streams) {
            const auto& stream = strand[active_group];
            if (stream.dna == &s)
                return &stream;
        }
    if (use_scaffold_stream)
        for (const auto& stream : scaffold_streams)
            if (stream.dna == &s)
                return &stream;
    return nullptr;
}
