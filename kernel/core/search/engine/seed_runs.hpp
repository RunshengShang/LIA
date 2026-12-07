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
