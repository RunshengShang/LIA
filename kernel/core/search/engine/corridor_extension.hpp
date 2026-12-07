#pragma once
// Narrow affine extension on anti-diagonals. Each lane represents one possible
// diagonal drift. Preserve the traceback and stop after both active fronts cool.
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#define LIA_USE_AVX __attribute__((target("avx2")))
LIA_USE_AVX inline competitive::Alignment corridor_piece(std::string_view q, std::string_view t) {
    constexpr int limit = 160, pad = 32, neg = -24000;
    competitive::Alignment out;
    int m = std::min({int(q.size()), limit, int(t.size()) + 16});
    int n = std::min({int(t.size()), limit, m + 16});
    if (!m || !n)
        return out;
    std::array<unsigned char, limit + 2 * pad> qc, tc;
    qc.fill(64);
    tc.fill(64);
    for (int i = 0; i < m; ++i) {
        int b = base(q[i]);
        qc[pad + i] = b < 0 ? 4 : b;
    }
    for (int j = 0; j < n; ++j) {
        int b = base(t[j]);
        tc[pad + n - 1 - j] = b < 0 ? 4 : b;
    }
    struct Front {
        short mat[18], ins[18], del[18], best[18];
    };
    Front front[3];
    for (auto& f : front)
        for (auto p : {f.mat, f.ins, f.del, f.best})
            std::fill(p, p + 18, short(neg));
    front[0].mat[8] = front[0].best[8] = 0;
    unsigned char trace[2 * limit + 1][16];
    const auto tbl = _mm_setr_epi8(-40, 11, 94, 2, 11, -31, 0, 94, 94, 0, -31, 11, 2, 94, 11, -40);
    // Table bytes are HOXD scores plus 125, interpreted unsigned.
    const auto zero = _mm256_setzero_si256(), low = _mm256_set1_epi16(neg);
    competitive::Config config;
    const auto go = _mm256_set1_epi16(config.gap_open + 18), ge = _mm256_set1_epi16(18);
    int peak = 0, bi = 0, bj = 0, last = 0;
    for (int d = 1; d <= m + n; ++d) {
        auto& f = front[d % 3];
        auto& prev = front[(d + 2) % 3];
        auto& diag = front[(d + 1) % 3];
        int origin = d / 2 - 7, offset = d % 2 == 0 ? 1 : 0;
        auto qa = _mm_loadu_si128((const __m128i*)(qc.data() + pad + origin - 1));
        auto tb = _mm_loadu_si128((const __m128i*)(tc.data() + pad + n - d + origin));
        auto ix = _mm_or_si128(_mm_and_si128(_mm_slli_epi16(qa, 2), _mm_set1_epi8(12)),
                               _mm_and_si128(tb, _mm_set1_epi8(3)));
        auto score = _mm256_sub_epi16(_mm256_cvtepu8_epi16(_mm_shuffle_epi8(tbl, ix)),
                                      _mm256_set1_epi16(125));
        auto unknown = _mm256_cvtepi8_epi16(_mm_cmpgt_epi8(_mm_max_epu8(qa, tb), _mm_set1_epi8(3)));
        score = _mm256_blendv_epi8(score, _mm256_set1_epi16(-1000), unknown);
        auto invalid =
            _mm256_cvtepi8_epi16(_mm_cmpeq_epi8(_mm_max_epu8(qa, tb), _mm_set1_epi8(64)));
        auto mm = _mm256_adds_epi16(_mm256_loadu_si256((const __m256i*)(diag.best + 1)), score);
        auto io = _mm256_subs_epi16(_mm256_loadu_si256((const __m256i*)(prev.mat + offset)), go);
        auto ie = _mm256_subs_epi16(_mm256_loadu_si256((const __m256i*)(prev.ins + offset)), ge);
        auto do_ =
            _mm256_subs_epi16(_mm256_loadu_si256((const __m256i*)(prev.mat + offset + 1)), go);
        auto de =
            _mm256_subs_epi16(_mm256_loadu_si256((const __m256i*)(prev.del + offset + 1)), ge);
        auto ii = _mm256_max_epi16(io, ie), dd = _mm256_max_epi16(do_, de);
        auto mi = _mm256_max_epi16(mm, ii);
        auto state = _mm256_and_si256(_mm256_cmpgt_epi16(ii, mm), _mm256_set1_epi16(1));
        state = _mm256_blendv_epi8(state, _mm256_set1_epi16(2), _mm256_cmpgt_epi16(dd, mi));
        state = _mm256_or_si256(state,
                                _mm256_and_si256(_mm256_cmpgt_epi16(ie, io), _mm256_set1_epi16(4)));
        state = _mm256_or_si256(
            state, _mm256_and_si256(_mm256_cmpgt_epi16(de, do_), _mm256_set1_epi16(8)));
        auto bytes =
            _mm_packus_epi16(_mm256_castsi256_si128(state), _mm256_extracti128_si256(state, 1));
        _mm_storeu_si128((__m128i*)trace[d], bytes);
        auto best = _mm256_blendv_epi8(_mm256_max_epi16(mi, dd), low, invalid);
        _mm256_storeu_si256((__m256i*)(f.best + 1), best);
        _mm256_storeu_si256((__m256i*)(f.mat + 1), _mm256_blendv_epi8(mm, low, invalid));
        _mm256_storeu_si256((__m256i*)(f.ins + 1), _mm256_blendv_epi8(ii, low, invalid));
        _mm256_storeu_si256((__m256i*)(f.del + 1), _mm256_blendv_epi8(dd, low, invalid));
        if (d <= 16) {
            int k = -origin;
            if (k >= 0 && k < 16 && d <= n)
                f.del[k + 1] = f.best[k + 1] = -config.gap_open - 18 * d;
            k = d - origin;
            if (k >= 0 && k < 16 && d <= m)
                f.ins[k + 1] = f.best[k + 1] = -config.gap_open - 18 * d;
        }
        auto half = _mm_max_epi16(_mm256_castsi256_si128(best), _mm256_extracti128_si256(best, 1));
        half = _mm_max_epi16(half, _mm_shuffle_epi32(half, 0x4e));
        half = _mm_max_epi16(half, _mm_shuffle_epi32(half, 0xb1));
        half = _mm_max_epi16(half, _mm_shufflelo_epi16(half, 0xb1));
        int now = short(_mm_extract_epi16(half, 0));
        if (now > peak) {
            int mask = _mm256_movemask_epi8(_mm256_cmpeq_epi16(best, _mm256_set1_epi16(now)));
            bi = origin + __builtin_ctz(unsigned(mask)) / 2;
            bj = d - bi;
            peak = now;
        }
        if (d > 16 && now < peak - 1800 && last < peak - 1800)
            break;
        last = now;
    }
    out.score = peak;
    out.nq = bi;
    out.nt = bj;
    int i = bi, j = bj, state = 3;
    while (i || j) {
        if (!i) {
            out.ops.append(j, 'D');
            break;
        }
        if (!j) {
            out.ops.append(i, 'I');
            break;
        }
        int d = i + j;
        auto mark = trace[d][i - (d / 2 - 7)];
        if (state == 3)
            state = mark & 3;
        if (state == 0) {
            out.ops += 'M';
            --i;
            --j;
            state = 3;
        } else if (state == 1) {
            out.ops += 'I';
            --i;
            state = (mark & 4) ? 1 : 0;
        } else {
            out.ops += 'D';
            --j;
            state = (mark & 8) ? 2 : 0;
        }
    }
    std::reverse(out.ops.begin(), out.ops.end());
    return out;
}
#include <engine/corridor_cache.inc>
#endif
inline competitive::Alignment corridor_flank(std::string_view q, std::string_view t, bool left) {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    if (__builtin_cpu_supports("avx2")) {
        int m = std::min(768, int(q.size())), n = std::min(768, int(t.size()));
        std::array<char, 768> a, b;
        if (left) {
            std::reverse_copy(q.end() - m, q.end(), a.begin());
            std::reverse_copy(t.end() - n, t.end(), b.begin());
            q = std::string_view(a.data(), m);
            t = std::string_view(b.data(), n);
        } else {
            q = q.substr(0, m);
            t = t.substr(0, n);
        }
        competitive::Alignment out;
        while (out.nq < m && out.nt < n) {
            auto p = cached_corridor_piece(q.substr(out.nq), t.substr(out.nt));
            if (p.score <= 0)
                break;
            out.ops += p.ops;
            out.nq += p.nq;
            out.nt += p.nt;
            out.score += p.score;
            if (std::min(p.nq, p.nt) < 130)
                break;
        }
        if (left)
            std::reverse(out.ops.begin(), out.ops.end());
        return out;
    }
#endif
    return collinear::flank(q, t, left);
}
