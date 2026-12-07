// Included in the chromosome namespace, after PeptideSeed and Translation.
// One cache-line fetch checks two bits before a bucket is read. A negative
// result is conclusive; the full bucket and seed checks still decide matches.
class MaxPresence {
    std::vector<uint64_t> words;
    uint32_t word_mask = 0;
    static uint64_t fingerprint(uint32_t h) {
        return (1ull << (h & 63)) | (1ull << (h >> 26));
    }

  public:
    void allocate(size_t n) {
        if (n < 32768)
            return;
        size_t count = 1024;
        while (count < ((n + 7) / 8) && count < (1u << 21))
            count *= 2;
        words.resize(count);
        word_mask = uint32_t(count - 1);
    }
    void add(uint32_t h) {
        if (!words.empty())
            words[(h >> 6) & word_mask] |= fingerprint(h);
    }
    bool possible(uint32_t h) const {
        if (words.empty())
            return true;
        auto f = fingerprint(h);
        return (words[(h >> 6) & word_mask] & f) == f;
    }
};

class PeptideIndex {
    struct __attribute__((packed)) Small {
        uint32_t coordinate;
        uint16_t tag;
    };
    struct Wide {
        uint32_t coordinate, tag;
    };
    static_assert(sizeof(Small) == 6);
    MaxPresence presence;
    unsigned bits = 20;
    std::vector<unsigned> offsets;
    std::vector<Small> small;
    std::vector<Wide> wide;
    uint32_t bucket(uint32_t h) const {
        return h >> (32 - bits);
    }
    template <class T>
    void build(const std::array<Translation, 2>& q, std::vector<T>& store,
               const std::vector<PeptideSeed>* sampled) {
        const unsigned original = offsets.back();
        store.resize(original);
        auto insert = [&](uint32_t h, uint32_t coord) {
            auto& e = store[--offsets[bucket(h) + 1]];
            e.coordinate = coord;
            e.tag = static_cast<decltype(e.tag)>(h);
        };
        if (sampled) {
            for (auto w : *sampled)
                insert(w.hash, w.coordinate);
        } else
            for (unsigned r = 0; r < 2; ++r)
                q[r].sample([&](uint32_t h, int x) { insert(h, (uint32_t(x) << 1) | r); });
        // Each decremented end offset is now the start of the same bucket.
        std::move(offsets.begin() + 1, offsets.end(), offsets.begin());
        offsets.back() = original;
        unsigned kept = 0;
        for (unsigned k = 0; k + 1 < offsets.size(); ++k) {
            unsigned i = offsets[k], end = offsets[k + 1];
            offsets[k] = kept;
            if (i == end)
                continue;
            std::sort(store.begin() + i, store.begin() + end, [](const T& a, const T& b) {
                return a.tag != b.tag ? a.tag < b.tag : a.coordinate < b.coordinate;
            });
            while (i < end) {
                unsigned j = i + 1;
                while (j < end && store[j].tag == store[i].tag)
                    ++j;
                if (j - i <= 8)
                    for (; i < j; ++i)
                        store[kept++] = store[i];
                i = j;
            }
        }
        store.resize(kept);
        offsets.back() = kept;
        presence.allocate(kept);
        const uint32_t low = uint32_t((uint64_t(1) << (32 - bits)) - 1);
        for (unsigned k = 0; k + 1 < offsets.size(); ++k)
            for (unsigned i = offsets[k]; i < offsets[k + 1]; ++i)
                presence.add((k << (32 - bits)) | (uint32_t(store[i].tag) & low));
    }
    template <class T, class F> void probe(const std::vector<T>& store, uint32_t h, F& emit) const {
        const auto tag = static_cast<decltype(T::tag)>(h);
        auto b = bucket(h);
        for (unsigned i = offsets[b]; i < offsets[b + 1]; ++i)
            if (store[i].tag == tag)
                emit(store[i].coordinate);
    }

  public:
    explicit PeptideIndex(const std::array<Translation, 2>& q) {
        size_t windows = 0;
        if (q[0].runs) {
            for (auto span : q[0].runs->spans)
                windows += std::max(0, span.second - span.first - 20);
            bits = 4;
            while (bits < 20 && (1u << bits) < windows / 3)
                ++bits;
        }
        offsets.resize((1u << bits) + 1);
        // At most one seed per eligible window and strand. Cap scratch
        // at 512 KiB; larger inputs retain the bounded two-pass builder.
        bool save = q[0].runs && windows <= 32768;
        std::vector<PeptideSeed> sampled;
        for (unsigned r = 0; r < 2; ++r)
            q[r].sample([&](uint32_t h, int x) {
                ++offsets[bucket(h) + 1];
                if (save)
                    sampled.push_back({h, (uint32_t(x) << 1) | r});
            });
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        if (bits >= 16)
            build(q, small, save ? &sampled : nullptr);
        else
            build(q, wide, save ? &sampled : nullptr);
    }
    size_t size() const {
        return offsets.back();
    }
    template <class F> bool each_key(F f) const {
        auto visit = [&](const auto& store) {
            uint32_t low = uint32_t((uint64_t(1) << (32 - bits)) - 1);
            for (size_t k = 0; k + 1 < offsets.size(); ++k) {
                for (unsigned i = offsets[k], end = offsets[k + 1]; i < end;) {
                    auto tag = store[i].tag;
                    if (!f((uint32_t(k) << (32 - bits)) | (uint32_t(tag) & low)))
                        return false;
                    do {
                        ++i;
                    } while (i < end && store[i].tag == tag);
                }
            }
            return true;
        };
        return bits >= 16 ? visit(small) : visit(wide);
    }
    bool empty() const {
        return offsets.back() == 0;
    }
    bool possible(uint32_t h) const {
        return presence.possible(h);
    }
    bool pipeline_probes() const {
        return offsets.back() >= 32768;
    }
    void prefetch_offset(uint32_t h) const {
        __builtin_prefetch(&offsets[bucket(h)], 0, 1);
    }
    void prefetch_seeds(uint32_t h) const {
        auto b = bucket(h), i = offsets[b];
        if (i == offsets[b + 1])
            return;
        if (bits >= 16)
            __builtin_prefetch(&small[i], 0, 0);
        else
            __builtin_prefetch(&wide[i], 0, 0);
    }
    template <class F> void matches(uint32_t h, F emit) const {
        if (bits >= 16)
            probe(small, h, emit);
        else
            probe(wide, h, emit);
    }
};
