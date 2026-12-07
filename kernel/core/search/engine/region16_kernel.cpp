// Exact int16 AVX2 local SW with a proven score bound and existing fallback.
#include <engine/region16_kernel.hpp>
#include <algorithm>
#include <cstdint>
#include <vector>
extern "C" int region_sw_simd(const char* q, int m, const char* t, int n, int model, int* ends,
                              char* ops, int capacity);
#if defined(LIA_ENABLE_AVX2) && (defined(__x86_64__) || defined(__i386__))
#include <immintrin.h>
#define LIA_REGION16_AVX2 1
#define LIA_REGION16_TARGET __attribute__((target("avx2")))
namespace {
constexpr int negative = -32768;
inline int code(char c) {
    return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4;
}
inline bool valid_base(char c) {
    return c == 'A' || c == 'C' || c == 'G' || c == 'T';
}
inline bool earlier(int i, int j, int bi, int bj) {
    return i < bi || (i == bi && j < bj);
}
LIA_REGION16_TARGET inline __m256i blend(__m256i a, __m256i b, __m256i mask) {
    return _mm256_blendv_epi8(a, b, mask);
}

LIA_REGION16_TARGET int narrow_kernel(const char* q, int m, const char* t, int n, int model,
                                      int* ends, char* ops) {
    using C = std::int16_t;
    std::vector<C> qcode(static_cast<std::size_t>(m)), tcode(static_cast<std::size_t>(n));
    for (int i = 0; i < m; ++i)
        qcode[i] = static_cast<C>(code(q[i]));
    for (int j = 0; j < n; ++j)
        tcode[n - 1 - j] = static_cast<C>(code(t[j]));
    std::vector<C> d0(static_cast<std::size_t>(n) + 1, 0), d1 = d0;
    std::vector<C> vert(static_cast<std::size_t>(n) + 1, negative), horiz = vert;
    std::vector<std::size_t> offsets(static_cast<std::size_t>(m) + n + 2);
    std::size_t total = 0;
    // Widen diagonal counters, including their terminal increment.
    for (std::int64_t diagonal = 2; diagonal <= std::int64_t(m) + n; ++diagonal) {
        int d = static_cast<int>(diagonal);
        offsets[d] = total;
        total += static_cast<std::size_t>(std::min(m, d - 1) - std::max(1, d - n) + 1);
    }
    std::vector<std::uint8_t> trace(total);
    const auto one = _mm256_set1_epi16(1), four = _mm256_set1_epi16(4),
               zero = _mm256_setzero_si256();
    const auto negv = _mm256_set1_epi16(negative), two = _mm256_set1_epi16(2);
    int best = 0, bi = 0, bj = 0;
    for (std::int64_t diagonal = 2; diagonal <= std::int64_t(m) + n; ++diagonal) {
        int d = static_cast<int>(diagonal);
        const int lo = std::max(1, d - n), hi = std::min(m, d - 1);
        C* cur = (d & 1) ? d1.data() : d0.data();
        const C* prev = (d & 1) ? d0.data() : d1.data();
        int i = lo;
        for (; i + 15 <= hi; i += 16) {
            const int j0 = d - i, r = n - j0;
            const auto up_d = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(prev + r));
            const auto left_d = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(prev + r + 1));
            const auto diag_d = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(cur + r + 1));
            const auto up_v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(vert.data() + r));
            const auto left_h =
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(horiz.data() + r + 1));
            const auto qc =
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(qcode.data() + i - 1));
            const auto tc = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(tcode.data() + r));
            const auto valid =
                _mm256_and_si256(_mm256_cmpgt_epi16(four, qc), _mm256_cmpgt_epi16(four, tc));
            auto sub = _mm256_set1_epi16(model == 0 ? -3 : -2);
            if (model != 0)
                sub = blend(sub, _mm256_set1_epi16(-1),
                            _mm256_cmpeq_epi16(_mm256_xor_si256(qc, tc), two));
            sub = blend(sub, two, _mm256_cmpeq_epi16(qc, tc));
            auto score = blend(negv, _mm256_adds_epi16(diag_d, sub), valid);
            const auto ve = _mm256_subs_epi16(up_v, one), vo = _mm256_subs_epi16(up_d, four),
                       ie = _mm256_cmpgt_epi16(ve, vo);
            const auto he = _mm256_subs_epi16(left_h, one), ho = _mm256_subs_epi16(left_d, four),
                       de = _mm256_cmpgt_epi16(he, ho);
            const auto vv = blend(vo, ve, ie), hh = blend(ho, he, de);
            auto state = one;
            const auto take_v = _mm256_cmpgt_epi16(vv, score);
            score = blend(score, vv, take_v);
            state = blend(state, two, take_v);
            const auto take_h = _mm256_cmpgt_epi16(hh, score);
            score = blend(score, hh, take_h);
            state = blend(state, _mm256_set1_epi16(3), take_h);
            const auto reset =
                _mm256_or_si256(_mm256_cmpgt_epi16(zero, score), _mm256_cmpeq_epi16(zero, score));
            score = blend(score, zero, reset);
            state = blend(state, zero, reset);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(cur + r), score);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(vert.data() + r), vv);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(horiz.data() + r), hh);
            const auto bits =
                _mm256_or_si256(state, _mm256_or_si256(_mm256_and_si256(ie, four),
                                                       _mm256_and_si256(de, _mm256_set1_epi16(8))));
            _mm_storeu_si128(
                reinterpret_cast<__m128i*>(trace.data() + offsets[d] + i - lo),
                _mm_packus_epi16(_mm256_castsi256_si128(bits), _mm256_extracti128_si256(bits, 1)));
            if (_mm256_movemask_epi8(_mm256_cmpgt_epi16(
                    score, _mm256_set1_epi16(static_cast<short>(std::max(0, best - 1)))))) {
                alignas(32) C scores[16];
                _mm256_store_si256(reinterpret_cast<__m256i*>(scores), score);
                for (int lane = 0; lane < 16; ++lane) {
                    int v = scores[lane], ii = i + lane, jj = j0 - lane;
                    if (v > best || (v == best && v > 0 && earlier(ii, jj, bi, bj))) {
                        best = v;
                        bi = ii;
                        bj = jj;
                    }
                }
            }
        }
        for (; i <= hi; ++i) {
            const int j = d - i, r = n - j, up = prev[r], left = prev[r + 1], diag = cur[r + 1];
            const bool ie = int(vert[r]) - 1 > up - 4, de = int(horiz[r + 1]) - 1 > left - 4;
            const int vv = ie ? int(vert[r]) - 1 : up - 4,
                      hh = de ? int(horiz[r + 1]) - 1 : left - 4;
            vert[r] = static_cast<C>(vv);
            horiz[r] = static_cast<C>(hh);
            const char a = q[i - 1], b = t[j - 1];
            const bool tr = (a == 'A' && b == 'G') || (a == 'G' && b == 'A') ||
                            (a == 'C' && b == 'T') || (a == 'T' && b == 'C');
            const int sub = a == b ? 2 : model == 0 ? -3 : tr ? -1 : -2;
            int v = valid_base(a) && valid_base(b) ? diag + sub : negative;
            std::uint8_t state = 1;
            if (vv > v) {
                v = vv;
                state = 2;
            }
            if (hh > v) {
                v = hh;
                state = 3;
            }
            if (v <= 0) {
                v = 0;
                state = 0;
            }
            cur[r] = static_cast<C>(v);
            trace[offsets[d] + static_cast<std::size_t>(i - lo)] =
                state | (ie ? 4 : 0) | (de ? 8 : 0);
            if (v > best || (v == best && v > 0 && earlier(i, j, bi, bj))) {
                best = v;
                bi = i;
                bj = j;
            }
        }
    }
    int i = bi, j = bj, k = 0, state = 0;
    while (i > 0 && j > 0) {
        const auto bits =
            trace[offsets[i + j] + static_cast<std::size_t>(i - std::max(1, i + j - n))];
        if (state == 0) {
            state = bits & 3;
            if (state == 0)
                break;
        }
        if (state == 1) {
            ops[k++] = q[i - 1] == t[j - 1] ? '=' : 'X';
            --i;
            --j;
            state = 0;
        } else if (state == 2) {
            ops[k++] = 'I';
            --i;
            state = (bits & 4) ? 2 : 0;
        } else {
            ops[k++] = 'D';
            --j;
            state = (bits & 8) ? 3 : 0;
        }
    }
    std::reverse(ops, ops + k);
    ends[0] = i;
    ends[1] = bi;
    ends[2] = j;
    ends[3] = bj;
    ends[4] = best;
    return k;
}
}  // namespace
#endif
extern "C" int standalone_region16_eligible(int m, int n) {
#if defined(LIA_REGION16_AVX2)
    // For both original models, only matches have a positive score (+2).
    // Hence H<=2*min(m,n)<=30000. H>=0, finite gap states>=-4 and finite
    // candidates>=-5; saturation can only affect unreachable gap sentinels.
    return __builtin_cpu_supports("avx2") && m >= 16 && n >= 16 && std::min(m, n) <= 15000;
#else
    (void)m;
    (void)n;
    return 0;
#endif
}
extern "C" int standalone_region16_sw(const char* q, int m, const char* t, int n, int model,
                                      int* ends, char* ops, int capacity) {
    if (!q || !t || !ends || !ops || m < 0 || n < 0 ||
        std::int64_t(capacity) < std::int64_t(m) + n || model < 0 || model > 1)
        return -1;
#if defined(LIA_REGION16_AVX2)
    if (standalone_region16_eligible(m, n))
        return narrow_kernel(q, m, t, n, model, ends, ops);
#endif
    return region_sw_simd(q, m, t, n, model, ends, ops, capacity);
}
