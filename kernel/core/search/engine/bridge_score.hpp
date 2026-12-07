#pragma once
// Score the same affine band eight columns at a time. Most long attempted
// bridges fail the endpoint score. Those that pass still use the original trace.
inline bool bridge_can_score(std::string_view q, std::string_view t, int band) {
    const int m = q.size(), n = t.size();
    constexpr short neg = -22000;
    std::vector<short> h(n + 9, neg), v(n + 9, neg), out(n + 9, neg), vo(n + 9, neg);
    h[0] = 0;
    for (int j = 1; j <= std::min(n, band); ++j)
        h[j] = -7 - j;
    const __m128i one = _mm_set1_epi16(1), open = _mm_set1_epi16(8);
    const __m128i slope = _mm_set_epi16(7, 6, 5, 4, 3, 2, 1, 0);
    const __m128i negs = _mm_set1_epi16(neg);
    int last_lo = 0, last_hi = std::min(n, band);
    for (int i = 1; i <= m; ++i) {
        int center = int(int64_t(i) * n / m), lo = std::max(0, center - band),
            hi = std::min(n, center + band);
        std::fill(h.begin() + last_hi + 1, h.begin() + hi + 1, neg);
        std::fill(v.begin() + last_hi + 1, v.begin() + hi + 1, neg);
        if (lo > 0 && lo - 1 < last_lo)
            h[lo - 1] = neg;
        int j = lo;
        short left = neg, gap = neg;
        if (j == 0) {
            vo[0] = out[0] = std::max(h[0] - 8, v[0] - 1);
            left = out[0];
            ++j;
        }
        auto qa = _mm_set1_epi16(q[i - 1]);
        bool valid = base(q[i - 1]) >= 0;
        for (; j + 7 <= hi; j += 8) {
            auto up = _mm_loadu_si128((const __m128i*)(&h[j]));
            auto vert = _mm_max_epi16(_mm_sub_epi16(up, open),
                                      _mm_sub_epi16(_mm_loadu_si128((const __m128i*)(&v[j])), one));
            auto bases = _mm_unpacklo_epi8(_mm_loadl_epi64((const __m128i*)(t.data() + j - 1)),
                                           _mm_setzero_si128());
            auto match = valid ? _mm_cmpeq_epi16(bases, qa) : _mm_setzero_si128();
            auto subscore =
                _mm_sub_epi16(_mm_and_si128(match, _mm_set1_epi16(5)), _mm_set1_epi16(3));
            auto diag = _mm_add_epi16(_mm_loadu_si128((const __m128i*)(&h[j - 1])), subscore);
            auto best = _mm_max_epi16(diag, vert);
            // Inclusive prefix maximum of B[k]+k for horizontal affine gaps.
            auto prefix = _mm_add_epi16(best, slope);
            auto shift = [&](__m128i shifted, __m128i low) { return _mm_or_si128(shifted, low); };
            prefix =
                _mm_max_epi16(prefix, shift(_mm_slli_si128(prefix, 2), _mm_srli_si128(negs, 14)));
            prefix =
                _mm_max_epi16(prefix, shift(_mm_slli_si128(prefix, 4), _mm_srli_si128(negs, 12)));
            prefix =
                _mm_max_epi16(prefix, shift(_mm_slli_si128(prefix, 8), _mm_srli_si128(negs, 8)));
            auto before = shift(_mm_slli_si128(prefix, 2), _mm_srli_si128(negs, 14));
            auto horiz = _mm_max_epi16(
                _mm_sub_epi16(_mm_sub_epi16(before, slope), _mm_set1_epi16(7)),
                _mm_sub_epi16(_mm_set1_epi16(std::max(int(left) - 8, int(gap) - 1)), slope));
            auto total = _mm_max_epi16(best, horiz);
            _mm_storeu_si128((__m128i*)(&out[j]), total);
            _mm_storeu_si128((__m128i*)(&vo[j]), vert);
            left = out[j + 7];
            gap = short(_mm_extract_epi16(horiz, 7));
        }
        for (; j <= hi; ++j) {
            int vert = std::max(h[j] - 8, v[j] - 1);
            gap = std::max(left - 8, gap - 1);
            left = std::max({h[j - 1] + sub(q[i - 1], t[j - 1]), vert, int(gap)});
            out[j] = left;
            vo[j] = vert;
        }
        h.swap(out);
        v.swap(vo);
        last_lo = lo;
        last_hi = hi;
    }
    return h[n] >= 0;
}
