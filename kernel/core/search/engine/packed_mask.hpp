#pragma once

// One bit per unsupported seed base. Both strand orientations share the bits.
struct PackedMask {
    std::vector<uint64_t> invalid;
    int length = 0;

    void prepare(std::string& s) {

        size_t clean = 0;
#if defined(__SSE2__)
        for (; clean + 16 <= s.size(); clean += 16) {
            auto v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s.data() + clean));
            if (_mm_movemask_epi8(_mm_cmplt_epi8(v, _mm_set1_epi8(33))))
                break;
        }
#endif
        auto from = s.begin() + clean;
        s.erase(std::remove_if(from, s.end(), whitespace), s.end());
        if (s.empty() || s.size() > size_t(std::numeric_limits<int>::max()))
            throw std::runtime_error("DNA length outside supported alignment coordinates");
        length = int(s.size());
        invalid.assign((s.size() + 63) / 64, 0);
        size_t i = 0;
#if defined(__SSE2__)
        for (; i + 16 <= s.size(); i += 16) {
            auto* ptr = reinterpret_cast<__m128i*>(s.data() + i);
            auto v = _mm_loadu_si128(ptr);
            auto eq = [&](char c) { return _mm_cmpeq_epi8(v, _mm_set1_epi8(c)); };
            auto acgt =
                _mm_or_si128(_mm_or_si128(eq('A'), eq('C')), _mm_or_si128(eq('G'), eq('T')));
            uint64_t bad = uint16_t(~_mm_movemask_epi8(acgt));
            invalid[i / 64] |= bad << (i % 64);
            auto lower = _mm_and_si128(_mm_cmpgt_epi8(v, _mm_set1_epi8('a' - 1)),
                                       _mm_cmpgt_epi8(_mm_set1_epi8('z' + 1), v));
            _mm_storeu_si128(ptr, _mm_sub_epi8(v, _mm_and_si128(lower, _mm_set1_epi8(32))));
        }
#endif
        for (; i < s.size(); ++i) {
            char c = s[i];
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
                invalid[i / 64] |= uint64_t(1) << (i % 64);
            s[i] = upper(c);
        }
    }
    // Enumerate contiguous groups of set bits, bounded by a word and the window.
    template <class F> void spans(int a, int b, bool clear, F emit) const {
        size_t end = size_t(b);
        for (size_t base = size_t(a) & ~size_t(63); base < end; base += 64) {
            uint64_t bits = invalid[base / 64];
            if (clear)
                bits = ~bits;
            if (base < size_t(a))
                bits &= ~uint64_t(0) << (size_t(a) - base);
            if (end - base < 64)
                bits &= (uint64_t(1) << (end - base)) - 1;
            while (bits) {
                int lo = __builtin_ctzll(bits);
                uint64_t after = ~(bits >> lo);
                int hi = after ? lo + __builtin_ctzll(after) : 64;
                emit(int(base + lo), int(base + hi));
                bits = hi == 64 ? 0 : bits & (~uint64_t(0) << hi);
            }
        }
    }
    void window(std::string& out, std::string_view oriented, int pos, int n, bool rev) const {
        out.assign(oriented.substr(pos, n));
        int lo = rev ? length - pos - n : pos;
        spans(lo, lo + n, false, [&](int a, int b) {
            int off = rev ? lo + n - b : a - lo;
            std::fill_n(out.begin() + off, b - a, 'N');
        });
    }
};
