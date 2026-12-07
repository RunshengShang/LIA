#pragma once
// Clear spans are reused by both nucleotide and translated searches.
struct PortableSpacedKey {
    uint32_t operator()(uint64_t word) const {
        return spaced_key(word);
    }
};
#if defined(__x86_64__) && defined(__GNUC__)
struct BmiSpacedKey {
    uint32_t operator()(uint64_t word) const {
        constexpr uint64_t mask =
            255ull | (0xff00ull << 2) | (0x3f0000ull << 6) | (0xfc00000ull << 12);
        uint64_t key;
        __asm__("pext %2, %1, %0" : "=r"(key) : "r"(word), "r"(mask));
        return uint32_t(key);
    }
};
#endif
#include <engine/target_word_demand.hpp>
struct SeedRuns {
    std::vector<std::pair<int, int>> spans;
    explicit SeedRuns(std::string_view s) {
        size_t start = 0;
        while (start < s.size()) {
            size_t end = s.find('N', start);
            if (end == std::string_view::npos)
                end = s.size();
            if (end - start >= 20)
                spans.emplace_back(int(start), int(end));
            if (end == s.size())
                break;
            start = s.find_first_not_of('N', end);
        }
    }
    // Only shared target axes build this index. Positive candidates retain the
    // full spaced-word comparison even on chromosomes requiring wide coordinates.
    std::vector<uint32_t> word_offsets, word_positions;
    unsigned coordinate_bits = 0, word_shift = 0;
    uint32_t coordinate_mask = 0;
    const TargetWordDemand* demanded = nullptr;
    void prepare_postings(std::string_view dna, const TargetWordDemand* requested = nullptr) {
        auto prefixes = [](unsigned p) { return 3 * (p / 5) + (p % 5 + 1) / 2; };
        size_t n = 0;
        for (auto [lo, hi] : spans)
            n += prefixes(hi - 19) - prefixes(lo);
        if (requested && requested->slots.empty())
            requested = nullptr;
        if (n < 2048 || (!requested && n > (2u << 20)) || dna.size() > INT32_MAX)
            return;
        size_t estimate = requested ? size_t(n * requested->occupancy) : n;
        unsigned bits = 10;
        while (bits < 19 && (size_t(1) << bits) * 6 < estimate)
            ++bits;
        word_shift = 28 - bits;
        while ((uint64_t(1) << coordinate_bits) < dna.size())
            ++coordinate_bits;
        coordinate_mask = (uint32_t(1) << coordinate_bits) - 1;
        word_offsets.assign((1u << bits) + 1, 0);
        target_words(dna, [&](int, uint32_t k) {
            if (!requested || requested->has(k))
                ++word_offsets[(k >> word_shift) + 1];
        });
        std::partial_sum(word_offsets.begin(), word_offsets.end(), word_offsets.begin());
        n = word_offsets.back();
        if (n + word_offsets.size() > (2u << 20)) {
            std::vector<uint32_t>().swap(word_offsets);
            return;
        }
        demanded = requested;
        word_positions.resize(n);
        target_words(dna, [&](int y, uint32_t key) {
            if (requested && !requested->has(key))
                return;
            word_positions[--word_offsets[(key >> word_shift) + 1]] =
                uint32_t(y) | (key << coordinate_bits);
        });
        std::move(word_offsets.begin() + 1, word_offsets.end(), word_offsets.begin());
        word_offsets.back() = uint32_t(n);
    }
    template <class Visit>
    bool matching_positions(std::string_view dna, uint32_t key, Visit emit) const {
        unsigned bucket = key >> word_shift;
        uint32_t tag = key << coordinate_bits;
        for (unsigned i = word_offsets[bucket]; i < word_offsets[bucket + 1]; ++i) {
            uint32_t p = word_positions[i];
            if ((p & ~coordinate_mask) != tag)
                continue;
            unsigned y = p & coordinate_mask;
            if (word_shift > 32 - coordinate_bits) {
                uint64_t word = 0;
                for (unsigned j = 0; j < 20; ++j) {
                    auto c = static_cast<unsigned char>(dna[y + j]);
                    word = (word << 2) | (((c >> 1) ^ (c >> 2)) & 3);
                }
                if (PortableSpacedKey{}(word) != key)
                    continue;
            }
            if (!emit(int(y), key))
                return false;
        }
        return true;
    }

    SeedRuns reflected(int length) const {
        SeedRuns out{std::string_view{}};
        out.spans.reserve(spans.size());
        for (auto i = spans.rbegin(); i != spans.rend(); ++i)
            out.spans.emplace_back(length - i->second, length - i->first);
        return out;
    }
    template <class F> void words(std::string_view s, int stride, F emit) const {
#if defined(__x86_64__) && defined(__GNUC__)
        if (__builtin_cpu_supports("bmi2")) {
            words_impl(s, stride, emit, BmiSpacedKey{});
            return;
        }
#endif
        words_impl(s, stride, emit, PortableSpacedKey{});
    }
    template <class F, class Extract>
    void words_impl(std::string_view s, int stride, F& emit, Extract extract) const {
        if (stride == 4) {
            auto bits = [](unsigned char c) { return ((c >> 1) ^ (c >> 2)) & 3u; };
            for (auto [start, end] : spans) {
                int pos = start + (4 - start % 4) % 4;
                if (end - pos < 20)
                    continue;
                uint64_t word = 0;
                for (int i = pos; i < pos + 20; ++i)
                    word = (word << 2) | bits(s[i]);
                emit(pos, extract(word));
                for (; end - pos >= 24; pos += 4) {
                    const auto* p = reinterpret_cast<const unsigned char*>(s.data() + pos + 20);
                    uint32_t v = uint32_t(p[0]) | (uint32_t(p[1]) << 8) | (uint32_t(p[2]) << 16) |
                                 (uint32_t(p[3]) << 24);
                    v = ((v >> 1) ^ (v >> 2)) & 0x03030303u;
                    word = (word << 8) | ((v * 0x40100401u) >> 24);
                    emit(pos + 4, extract(word));
                }
            }
            return;
        }
        for (auto [start, end] : spans) {
            uint64_t word = 0;
            for (int i = start; i < end; ++i) {
                unsigned c = static_cast<unsigned char>(s[i]);
                word = (word << 2) | (((c >> 1) ^ (c >> 2)) & 3);
                int pos = i - 19;
                if (pos >= start && pos % stride == 0)
                    emit(pos, extract(word));
            }
        }
    }
    // On the target only positions 0, 2 and 4 of each five are probed.
    // Roll five bases at once and extract the same three windows in order.
    template <class F> void target_words(std::string_view s, F emit) const {
#if defined(__x86_64__) && defined(__GNUC__)
        if (__builtin_cpu_supports("bmi2")) {
            target_words_impl(s, emit, BmiSpacedKey{});
            return;
        }
#endif
        target_words_impl(s, emit, PortableSpacedKey{});
    }
    template <class F, class Extract>
    void target_words_impl(std::string_view s, F& emit, Extract extract) const {
        auto bits = [](unsigned c) { return ((c >> 1) ^ (c >> 2)) & 3u; };
        for (auto [start, end] : spans) {
            uint64_t word = 0;
            int i = start;
            for (; i < start + 19; ++i)
                word = (word << 2) | bits(s[i]);
            auto single = [&] {
                int pos = i - 19;
                word = (word << 2) | bits(s[i++]);
                if (pos % 5 != 1 && pos % 5 != 3)
                    emit(pos, extract(word));
            };
            while (i < end && (i - 19) % 5)
                single();
            while (i + 4 < end) {
                // Explicit byte order also works on big-endian hosts.
                const auto* raw = reinterpret_cast<const unsigned char*>(s.data() + i);
                uint32_t v = uint32_t(raw[0]) | (uint32_t(raw[1]) << 8) | (uint32_t(raw[2]) << 16) |
                             (uint32_t(raw[3]) << 24);
                v = ((v >> 1) ^ (v >> 2)) & 0x03030303u;
                unsigned four = (v * 0x40100401u) >> 24;
                word = (word << 10) | (four << 2) | bits(raw[4]);
                emit(i - 19, extract(word >> 8));
                emit(i - 17, extract(word >> 4));
                emit(i - 15, extract(word));
                i += 5;
            }
            while (i < end)
                single();
        }
    }
};
