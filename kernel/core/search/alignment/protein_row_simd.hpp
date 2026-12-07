// Eight target columns share an affine-gap prefix maximum with a constant
// extension penalty. Preserve the scalar traceback priority, including ties.
#if defined(__SSE2__)
inline Trace vector_local(std::string_view q, std::string_view t, int open, int extend, int prior) {
    const int n = int(t.size()), stride = (n + 7) & ~7;
    using Scores = std::vector<int16_t>;
    Scores profile(22 * stride), prev(stride + 1), row(stride + 1), vertical(stride + 1, -27000);
    for (int a = 0; a < 22; ++a)
        for (int j = 0; j < n; ++j)
            profile[a * stride + j] =
                ns_mat_blosum62[22 * a + ns_tab_aa20[static_cast<unsigned char>(t[j])]] + prior;
    std::vector<unsigned char> trace((q.size() + 1) * (n + 1));
    auto load = [](const int16_t* p) {
        return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p));
    };
    auto store = [](int16_t* p, __m128i v) { _mm_storeu_si128(reinterpret_cast<__m128i*>(p), v); };
    const auto zero = _mm_setzero_si128(), one = _mm_set1_epi16(1), two = _mm_set1_epi16(2);
    const auto three = _mm_set1_epi16(3), four = _mm_set1_epi16(4), eight = _mm_set1_epi16(8);
    const auto gap = _mm_set1_epi16(open), ext = _mm_set1_epi16(extend);
    const auto offsets = _mm_setr_epi16(0, extend, 2 * extend, 3 * extend, 4 * extend, 5 * extend,
                                        6 * extend, 7 * extend);
    int peak = 0, bi = 0, bj = 0;
    for (int i = 1; i <= int(q.size()); ++i) {
        const int16_t* subst = &profile[stride * ns_tab_aa20[static_cast<unsigned char>(q[i - 1])]];
        int horizontal = -27000, j = 1;
        for (; j + 7 <= n; j += 8) {
            auto diag = _mm_add_epi16(load(&prev[j - 1]), load(subst + j - 1));
            auto up = _mm_sub_epi16(load(&prev[j]), gap);
            auto vc = _mm_sub_epi16(load(&vertical[j]), ext);
            auto vert = _mm_max_epi16(up, vc);
            store(&vertical[j], vert);
            auto base = _mm_max_epi16(zero, _mm_max_epi16(diag, vert));
            // Bias the shifted prefix by +lane*extend, then unbias it.
            auto prefix = _mm_add_epi16(_mm_sub_epi16(base, gap), offsets);
            auto bias = _mm_set1_epi16(8192);
            prefix = _mm_add_epi16(prefix, bias);
            prefix = _mm_max_epi16(prefix, _mm_slli_si128(prefix, 2));
            prefix = _mm_max_epi16(prefix, _mm_slli_si128(prefix, 4));
            prefix = _mm_max_epi16(prefix, _mm_slli_si128(prefix, 8));
            auto previous = _mm_add_epi16(_mm_sub_epi16(_mm_slli_si128(prefix, 2), bias), ext);
            int first = std::max(int(row[j - 1]) - open, horizontal - extend);
            auto h = _mm_sub_epi16(_mm_max_epi16(_mm_set1_epi16(first), previous), offsets);
            auto best = _mm_max_epi16(base, h);
            store(&row[j], best);
            auto hprev = _mm_insert_epi16(_mm_slli_si128(h, 2), horizontal, 0);
            auto bext =
                _mm_cmpgt_epi16(_mm_sub_epi16(hprev, ext), _mm_sub_epi16(load(&row[j - 1]), gap));
            auto state = _mm_or_si128(_mm_and_si128(_mm_cmpeq_epi16(best, vert), two),
                                      _mm_andnot_si128(_mm_cmpeq_epi16(best, vert), three));
            state = _mm_or_si128(_mm_and_si128(_mm_cmpeq_epi16(best, diag), one),
                                 _mm_andnot_si128(_mm_cmpeq_epi16(best, diag), state));
            state = _mm_andnot_si128(_mm_cmpeq_epi16(best, zero), state);
            state = _mm_or_si128(state, _mm_or_si128(_mm_and_si128(_mm_cmpgt_epi16(vc, up), four),
                                                     _mm_and_si128(bext, eight)));
            _mm_storel_epi64(reinterpret_cast<__m128i*>(&trace[i * (n + 1) + j]),
                             _mm_packus_epi16(state, zero));
            horizontal = static_cast<int16_t>(_mm_extract_epi16(h, 7));
            if (_mm_movemask_epi8(_mm_cmpgt_epi16(best, _mm_set1_epi16(peak))))
                for (int k = j; k < j + 8; ++k)
                    if (row[k] > peak) {
                        peak = row[k];
                        bi = i;
                        bj = k;
                    }
        }
        for (; j <= n; ++j) {
            int diag = prev[j - 1] + subst[j - 1];
            bool vi = vertical[j] - extend > prev[j] - open,
                 hi = horizontal - extend > row[j - 1] - open;
            vertical[j] = std::max(vertical[j] - extend, prev[j] - open);
            horizontal = std::max(horizontal - extend, row[j - 1] - open);
            int best = std::max({0, diag, int(vertical[j]), horizontal});
            row[j] = best;
            trace[i * (n + 1) + j] = (best == 0             ? 0
                                      : best == diag        ? 1
                                      : best == vertical[j] ? 2
                                                            : 3) |
                                     (vi ? 4 : 0) | (hi ? 8 : 0);
            if (best > peak) {
                peak = best;
                bi = i;
                bj = j;
            }
        }
        row.swap(prev);
    }
    Trace result;
    result.score = peak;
    int state = 0;
    while (bi && bj) {
        int bits = trace[bi * (n + 1) + bj];
        if (!state)
            state = bits & 3;
        if (!state)
            break;
        if (state == 1) {
            result.codons.emplace_back(--bi, --bj);
            state = 0;
        } else if (state == 2) {
            --bi;
            state = bits & 4 ? 2 : 0;
        } else {
            --bj;
            state = bits & 8 ? 3 : 0;
        }
    }
    std::reverse(result.codons.begin(), result.codons.end());
    return result;
}
#endif
