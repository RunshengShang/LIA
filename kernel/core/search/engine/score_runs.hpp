#pragma once
// Included inside lia_compact. The common near-identical case can sum an
// entire exact canonical run without probing a 128 KiB substitution table.
inline int64_t score_alignment_run(const char* a, const char* b, int n,
                                   const std::array<int16_t, 256 * 256>& table) {
    int64_t sum = 0;
    int k = 0;
#if defined(__SSE2__)
    for (; n - k >= 16; k += 16) {
        const auto q = _mm_loadu_si128(reinterpret_cast<const __m128i*>(a + k));
        const auto t = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b + k));
        if (_mm_movemask_epi8(_mm_cmpeq_epi8(q, t)) == 65535) {
            auto is = [&](char c) { return _mm_cmpeq_epi8(q, _mm_set1_epi8(c)); };
            auto gc = _mm_or_si128(is('G'), is('C'));
            auto at = _mm_or_si128(is('A'), is('T'));
            if (_mm_movemask_epi8(_mm_or_si128(gc, at)) == 65535) {
                sum += 16 * 91 + 9 * __builtin_popcount(unsigned(_mm_movemask_epi8(gc)));
                continue;
            }
        }
        for (int j = k; j < k + 16; ++j)
            sum += table[unsigned(uint8_t(a[j])) * 256 + uint8_t(b[j])];
    }
#endif
    for (; k < n; ++k)
        sum += table[unsigned(uint8_t(a[k])) * 256 + uint8_t(b[k])];
    return sum;
}
