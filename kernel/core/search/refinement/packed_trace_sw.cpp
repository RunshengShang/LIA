// Exact full-rectangle local affine DP kernel for region_sw.
//
// The AVX2 path evaluates independent anti-diagonal cells in eight-wide
// batches.  It deliberately retains the original recurrence, tie ordering,
// traceback bits, and exhaustive cell count; it does not use a band, X-drop,
// or a work budget.  A scalar row-major implementation is retained for CPUs
// without AVX2 and as the small-input path.
#include <algorithm>
#include <cstdint>
#include <vector>

#if defined(LIA_ENABLE_AVX2) && (defined(__x86_64__) || defined(__i386__))
#include <immintrin.h>
#define LIA_HAS_AVX2 1
#endif

namespace {
constexpr int NEG = -1000000000;

inline bool dna(char c) {
    return c == 'A' || c == 'C' || c == 'G' || c == 'T';
}

inline bool transition(char a, char b) {
    return (a == 'A' && b == 'G') || (a == 'G' && b == 'A') || (a == 'C' && b == 'T') ||
           (a == 'T' && b == 'C');
}

inline int sub_score(char a, char b, int model) {
    if (a == b)
        return 2;
    if (model == 0)
        return -3;
    return transition(a, b) ? -1 : -2;
}

inline bool earlier(int i, int j, int bi, int bj) {
    return i < bi || (i == bi && j < bj);
}

int traceback(const char* q, const char* t, int m, int n, int* ends, char* ops, int capacity,
              int best, int bi, int bj, const std::vector<std::uint8_t>& trace,
              const std::vector<std::size_t>* offsets = nullptr) {
    int i = bi, j = bj, k = 0, state = 0;
    while (i > 0 && j > 0) {
        const std::size_t trace_index =
            offsets ? (*offsets)[i + j] + static_cast<std::size_t>(i - std::max(1, i + j - n))
                    : static_cast<std::size_t>(i) * static_cast<std::size_t>(n + 1) + j;
        const std::uint8_t tr = trace[trace_index];
        if (state == 0) {
            state = tr & 3;
            if (!state)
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
            state = (tr & 4) ? 2 : 0;
        } else {
            ops[k++] = 'D';
            --j;
            state = (tr & 8) ? 3 : 0;
        }
    }
    std::reverse(ops, ops + k);
    ends[0] = i;
    ends[1] = bi;
    ends[2] = j;
    ends[3] = bj;
    ends[4] = best;
    (void)m;
    (void)capacity;
    return k;
}

int scalar_kernel(const char* q, int m, const char* t, int n, int model, int* ends, char* ops,
                  int capacity) {
    std::vector<int> prev(static_cast<std::size_t>(n + 1), 0);
    std::vector<int> cur(static_cast<std::size_t>(n + 1), 0);
    std::vector<int> vert(static_cast<std::size_t>(n + 1), NEG);
    std::vector<std::uint8_t> trace(
        static_cast<std::size_t>(m + 1) * static_cast<std::size_t>(n + 1), 0);
    int best = 0, bi = 0, bj = 0;
    for (int i = 1; i <= m; ++i) {
        cur[0] = 0;
        int horiz = NEG;
        for (int j = 1; j <= n; ++j) {
            const bool ie = vert[j] - 1 > prev[j] - 4;
            vert[j] = ie ? vert[j] - 1 : prev[j] - 4;
            const bool de = horiz - 1 > cur[j - 1] - 4;
            horiz = de ? horiz - 1 : cur[j - 1] - 4;
            const char a = q[i - 1], b = t[j - 1];
            const bool valid = dna(a) && dna(b);
            int v = valid ? prev[j - 1] + sub_score(a, b, model) : NEG;
            std::uint8_t state = 1;
            if (vert[j] > v) {
                v = vert[j];
                state = 2;
            }
            if (horiz > v) {
                v = horiz;
                state = 3;
            }
            if (v <= 0) {
                v = 0;
                state = 0;
            }
            cur[j] = v;
            trace[static_cast<std::size_t>(i) * static_cast<std::size_t>(n + 1) + j] =
                static_cast<std::uint8_t>(state | (ie ? 4 : 0) | (de ? 8 : 0));
            if (v > best) {
                best = v;
                bi = i;
                bj = j;
            }
        }
        prev.swap(cur);
    }
    return traceback(q, t, m, n, ends, ops, capacity, best, bi, bj, trace);
}

#if defined(LIA_HAS_AVX2)
#if defined(__GNUC__) || defined(__clang__)
#define LIA_AVX2_TARGET __attribute__((target("avx2")))
#else
#define LIA_AVX2_TARGET
#endif
LIA_AVX2_TARGET inline __m256i blend_i32(__m256i a, __m256i b, __m256i mask) {
    return _mm256_blendv_epi8(a, b, mask);
}

LIA_AVX2_TARGET inline __m256i gather_i32(const int* base, __m256i idx) {
    return _mm256_i32gather_epi32(base, idx, 4);
}

LIA_AVX2_TARGET int avx2_kernel(const char* q, int m, const char* t, int n, int model, int* ends,
                                char* ops, int capacity) {
    std::vector<int> qcode(static_cast<std::size_t>(m));
    std::vector<int> tcode(static_cast<std::size_t>(n));
    for (int i = 0; i < m; ++i) {
        qcode[i] = q[i] == 'A' ? 0 : q[i] == 'C' ? 1 : q[i] == 'G' ? 2 : q[i] == 'T' ? 3 : 4;
    }
    for (int j = 0; j < n; ++j) {
        tcode[n - 1 - j] = t[j] == 'A'   ? 0
                           : t[j] == 'C' ? 1
                           : t[j] == 'G' ? 2
                           : t[j] == 'T' ? 3
                                         : 4;
    }
    // Each parity array retains D from two anti-diagonals ago, which is the
    // diagonal predecessor.  v/h only need the immediately preceding one.
    std::vector<int> d0(static_cast<std::size_t>(n + 1), 0);
    std::vector<int> d1(static_cast<std::size_t>(n + 1), 0);
    std::vector<int> vert(static_cast<std::size_t>(n + 1), NEG);
    std::vector<int> horiz(static_cast<std::size_t>(n + 1), NEG);
    // Pack each anti-diagonal contiguously. Every interior cell occupies one
    // byte; size_t offsets keep the layout safe beyond 32-bit cell counts.
    std::vector<std::size_t> offsets(static_cast<std::size_t>(m) + n + 2);
    std::size_t total = 0;
    for (int d = 2; d <= m + n; ++d) {
        offsets[d] = total;
        total += static_cast<std::size_t>(std::min(m, d - 1) - std::max(1, d - n) + 1);
    }
    std::vector<std::uint8_t> trace(total);
    const __m256i ones = _mm256_set1_epi32(1);
    const __m256i four = _mm256_set1_epi32(4);
    const __m256i negv = _mm256_set1_epi32(NEG);
    const __m256i zero = _mm256_setzero_si256();
    int best = 0, bi = 0, bj = 0;
    for (int diag = 2; diag <= m + n; ++diag) {
        const int lo = std::max(1, diag - n);
        const int hi = std::min(m, diag - 1);
        int i = lo;
        int* dcur = (diag & 1) ? d1.data() : d0.data();
        const int* dprev = (diag & 1) ? d0.data() : d1.data();
        const int* ddiag = dcur;
        for (; i + 7 <= hi; i += 8) {
            const int j0 = diag - i;
            const int r0 = n - j0;
            const __m256i up_d = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dprev + r0));
            const __m256i left_d =
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(dprev + r0 + 1));
            const __m256i up_v =
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(vert.data() + r0));
            const __m256i left_h =
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(horiz.data() + r0 + 1));
            const __m256i diag_d =
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ddiag + r0 + 1));
            const __m256i qe = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&qcode[i - 1]));
            const __m256i te =
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(tcode.data() + r0));
            const __m256i qvalid = _mm256_cmpgt_epi32(four, qe);
            const __m256i tvalid = _mm256_cmpgt_epi32(four, te);
            const __m256i valid = _mm256_and_si256(qvalid, tvalid);
            const __m256i eq = _mm256_cmpeq_epi32(qe, te);
            const __m256i trans =
                _mm256_cmpeq_epi32(_mm256_xor_si256(qe, te), _mm256_set1_epi32(2));
            __m256i sub = _mm256_set1_epi32(model == 0 ? -3 : -2);
            if (model != 0)
                sub = blend_i32(sub, _mm256_set1_epi32(-1), trans);
            sub = blend_i32(sub, _mm256_set1_epi32(2), eq);
            __m256i diag_score = _mm256_add_epi32(diag_d, sub);
            diag_score = blend_i32(negv, diag_score, valid);
            const __m256i vert_ext = _mm256_sub_epi32(up_v, ones);
            const __m256i vert_open = _mm256_sub_epi32(up_d, four);
            const __m256i ie = _mm256_cmpgt_epi32(vert_ext, vert_open);
            const __m256i vv = blend_i32(vert_open, vert_ext, ie);
            const __m256i horiz_ext = _mm256_sub_epi32(left_h, ones);
            const __m256i horiz_open = _mm256_sub_epi32(left_d, four);
            const __m256i de = _mm256_cmpgt_epi32(horiz_ext, horiz_open);
            const __m256i hh = blend_i32(horiz_open, horiz_ext, de);
            __m256i state = _mm256_set1_epi32(1);
            __m256i score = diag_score;
            const __m256i take_v = _mm256_cmpgt_epi32(vv, score);
            score = blend_i32(score, vv, take_v);
            state = blend_i32(state, _mm256_set1_epi32(2), take_v);
            const __m256i take_h = _mm256_cmpgt_epi32(hh, score);
            score = blend_i32(score, hh, take_h);
            state = blend_i32(state, _mm256_set1_epi32(3), take_h);
            const __m256i reset = _mm256_cmpgt_epi32(zero, score);
            // reset is score < 0; scores equal to zero also reset.
            const __m256i eqzero = _mm256_cmpeq_epi32(score, zero);
            const __m256i reset_any = _mm256_or_si256(reset, eqzero);
            score = blend_i32(score, zero, reset_any);
            state = blend_i32(state, zero, reset_any);
            // All predecessor vectors were loaded before any write. The next
            // batch reads only untouched indices beyond these eight cells.
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(vert.data() + r0), vv);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(horiz.data() + r0), hh);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dcur + r0), score);
            const __m256i bits =
                _mm256_or_si256(state, _mm256_or_si256(_mm256_and_si256(ie, four),
                                                       _mm256_and_si256(de, _mm256_set1_epi32(8))));
            const __m128i words =
                _mm_packs_epi32(_mm256_castsi256_si128(bits), _mm256_extracti128_si256(bits, 1));
            const __m128i bytes = _mm_packus_epi16(words, _mm_setzero_si128());
            _mm_storel_epi64(reinterpret_cast<__m128i*>(trace.data() + offsets[diag] + i - lo),
                             bytes);
            // Include positive ties because anti-diagonal traversal is not the
            // original row-major order. Preserve its earliest best endpoint.
            const __m256i possible =
                _mm256_cmpgt_epi32(score, _mm256_set1_epi32(std::max(0, best - 1)));
            if (_mm256_movemask_epi8(possible)) {
                alignas(32) int scores[8];
                _mm256_store_si256(reinterpret_cast<__m256i*>(scores), score);
                for (int lane = 0; lane < 8; ++lane) {
                    const int ii = i + lane, jj = j0 - lane, v = scores[lane];
                    if (v > best || (v == best && v > 0 && earlier(ii, jj, bi, bj))) {
                        best = v;
                        bi = ii;
                        bj = jj;
                    }
                }
            }
        }
        for (; i <= hi; ++i) {
            const int j = diag - i, r = n - j;
            const int up_d = dprev[r], left_d = dprev[r + 1], diag_d = ddiag[r + 1];
            const bool ie = vert[r] - 1 > up_d - 4;
            vert[r] = ie ? vert[r] - 1 : up_d - 4;
            const bool de = horiz[r + 1] - 1 > left_d - 4;
            horiz[r] = de ? horiz[r + 1] - 1 : left_d - 4;
            const char a = q[i - 1], b = t[j - 1];
            int v = (dna(a) && dna(b)) ? diag_d + sub_score(a, b, model) : NEG;
            std::uint8_t state = 1;
            if (vert[r] > v) {
                v = vert[r];
                state = 2;
            }
            if (horiz[r] > v) {
                v = horiz[r];
                state = 3;
            }
            if (v <= 0) {
                v = 0;
                state = 0;
            }
            dcur[r] = v;
            trace[offsets[diag] + static_cast<std::size_t>(i - lo)] =
                static_cast<std::uint8_t>(state | (ie ? 4 : 0) | (de ? 8 : 0));
            if (v > best || (v == best && v > 0 && earlier(i, j, bi, bj))) {
                best = v;
                bi = i;
                bj = j;
            }
        }
    }
    return traceback(q, t, m, n, ends, ops, capacity, best, bi, bj, trace, &offsets);
}
#endif
}  // namespace

extern "C" int packed_trace_sw(const char* q, int m, const char* t, int n, int model, int* ends,
                               char* ops, int capacity) {
    if (!q || !t || !ends || !ops || m < 0 || n < 0 || capacity < m + n || model < 0 || model > 1)
        return -1;
#if defined(LIA_HAS_AVX2)
    if (__builtin_cpu_supports("avx2") && m >= 8 && n >= 8)
        return avx2_kernel(q, m, t, n, model, ends, ops, capacity);
#endif
    return scalar_kernel(q, m, t, n, model, ends, ops, capacity);
}

extern "C" int region_sw_simd(const char* q, int m, const char* t, int n, int model, int* ends,
                              char* ops, int capacity) {
    return packed_trace_sw(q, m, t, n, model, ends, ops, capacity);
}
