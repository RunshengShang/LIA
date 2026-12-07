// Exact fixed-origin affine DP using independent anti-diagonal SIMD cells.
// The scalar oracle is retained for non-AVX2 CPUs and narrow rectangles.
#include <engine/anchored_kernel.hpp>
#include <limits>

#define lia_anchored_dp standalone_anchored_scalar
#include <refinement/anchored_dp.cpp>
#undef lia_anchored_dp

#if defined(LIA_ENABLE_AVX2) && (defined(__x86_64__) || defined(__i386__))
#include <immintrin.h>
#define LIA_ANCHORED_AVX2 1
#define LIA_ANCHORED_TARGET __attribute__((target("avx2")))
namespace {
struct Wide {
    using Cell = int;
    static constexpr int lanes = 8, neg = -1000000000;
    LIA_ANCHORED_TARGET static __m256i set(int x) {
        return _mm256_set1_epi32(x);
    }
    LIA_ANCHORED_TARGET static __m256i add(__m256i a, __m256i b) {
        return _mm256_add_epi32(a, b);
    }
    LIA_ANCHORED_TARGET static __m256i sub(__m256i a, __m256i b) {
        return _mm256_sub_epi32(a, b);
    }
    LIA_ANCHORED_TARGET static __m256i gt(__m256i a, __m256i b) {
        return _mm256_cmpgt_epi32(a, b);
    }
    LIA_ANCHORED_TARGET static __m256i eq(__m256i a, __m256i b) {
        return _mm256_cmpeq_epi32(a, b);
    }
    LIA_ANCHORED_TARGET static void store_trace(std::uint8_t* target, __m256i bits) {
        const auto words =
            _mm_packs_epi32(_mm256_castsi256_si128(bits), _mm256_extracti128_si256(bits, 1));
        _mm_storel_epi64(reinterpret_cast<__m128i*>(target),
                         _mm_packus_epi16(words, _mm_setzero_si128()));
    }
};
struct Narrow {
    using Cell = std::int16_t;
    static constexpr int lanes = 16, neg = -32768;
    LIA_ANCHORED_TARGET static __m256i set(int x) {
        return _mm256_set1_epi16(static_cast<short>(x));
    }
    // Saturation only preserves the unreachable sentinel. The dispatch bound
    // m+n<=30000 keeps every reachable score, boundary and gap candidate
    // strictly inside int16 range; max score is at most 2*min(m,n)<=30000.
    LIA_ANCHORED_TARGET static __m256i add(__m256i a, __m256i b) {
        return _mm256_adds_epi16(a, b);
    }
    LIA_ANCHORED_TARGET static __m256i sub(__m256i a, __m256i b) {
        return _mm256_subs_epi16(a, b);
    }
    LIA_ANCHORED_TARGET static __m256i gt(__m256i a, __m256i b) {
        return _mm256_cmpgt_epi16(a, b);
    }
    LIA_ANCHORED_TARGET static __m256i eq(__m256i a, __m256i b) {
        return _mm256_cmpeq_epi16(a, b);
    }
    LIA_ANCHORED_TARGET static void store_trace(std::uint8_t* target, __m256i bits) {
        _mm_storeu_si128(
            reinterpret_cast<__m128i*>(target),
            _mm_packus_epi16(_mm256_castsi256_si128(bits), _mm256_extracti128_si256(bits, 1)));
    }
};
LIA_ANCHORED_TARGET inline __m256i blend(__m256i a, __m256i b, __m256i mask) {
    return _mm256_blendv_epi8(a, b, mask);
}
inline bool valid_base(char c) {
    return c == 'A' || c == 'C' || c == 'G' || c == 'T';
}
inline int code(char c) {
    return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4;
}
inline bool earlier(int i, int j, int bi, int bj) {
    return i < bi || (i == bi && j < bj);
}

template <class V>
LIA_ANCHORED_TARGET int vector_kernel(const char* q, int m, const char* t, int n, int extension,
                                      int* ends, char* ops) {
    using C = typename V::Cell;
    std::vector<C> qcode(static_cast<std::size_t>(m)), tcode(static_cast<std::size_t>(n));
    for (int i = 0; i < m; ++i)
        qcode[i] = static_cast<C>(code(q[i]));
    for (int j = 0; j < n; ++j)
        tcode[n - 1 - j] = static_cast<C>(code(t[j]));
    std::vector<C> d0(static_cast<std::size_t>(n) + 1, static_cast<C>(V::neg));
    std::vector<C> d1 = d0, vert = d0, horiz = d0;
    d0[n] = 0;
    std::vector<std::size_t> offsets(static_cast<std::size_t>(m) + n + 2);
    std::size_t total = 0;
    for (int d : standalone_anchored_detail::diagonal_range(m + n)) {
        offsets[d] = total;
        total += static_cast<std::size_t>(std::min(m, d - 1) - std::max(1, d - n) + 1);
    }
    std::vector<std::uint8_t> trace(total);
    const auto one = V::set(1), four = V::set(4), negv = V::set(V::neg);
    int best = 0, bi = 0, bj = 0;
    for (int d : standalone_anchored_detail::diagonal_range(m + n)) {
        const int lo = std::max(1, d - n), hi = std::min(m, d - 1);
        C* cur = (d & 1) ? d1.data() : d0.data();
        C* prev = (d & 1) ? d0.data() : d1.data();
        // Initialize the previous anti-diagonal's finite fixed-origin
        // boundaries. The diagonal predecessor retains its older boundary.
        if (d - 1 <= n)
            prev[n - (d - 1)] = static_cast<C>(-4 - (d - 2));
        if (d - 1 <= m)
            prev[n] = static_cast<C>(-4 - (d - 2));
        int i = lo;
        for (; i + V::lanes - 1 <= hi; i += V::lanes) {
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
            const auto valid = _mm256_and_si256(V::gt(four, qc), V::gt(four, tc));
            const auto eq = V::eq(qc, tc), tr = V::eq(_mm256_xor_si256(qc, tc), V::set(2));
            auto sub = blend(V::set(-2), V::set(-1), tr);
            sub = blend(sub, V::set(2), eq);
            auto score = blend(negv, V::add(diag_d, sub), valid);
            const auto ve = V::sub(up_v, one), vo = V::sub(up_d, four), ie = V::gt(ve, vo);
            const auto he = V::sub(left_h, one), ho = V::sub(left_d, four), de = V::gt(he, ho);
            const auto vv = blend(vo, ve, ie), hh = blend(ho, he, de);
            auto state = one;
            const auto take_v = V::gt(vv, score);
            score = blend(score, vv, take_v);
            state = blend(state, V::set(2), take_v);
            const auto take_h = V::gt(hh, score);
            score = blend(score, hh, take_h);
            state = blend(state, V::set(3), take_h);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(cur + r), score);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(vert.data() + r), vv);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(horiz.data() + r), hh);
            V::store_trace(
                trace.data() + offsets[d] + i - lo,
                _mm256_or_si256(state, _mm256_or_si256(_mm256_and_si256(ie, four),
                                                       _mm256_and_si256(de, V::set(8)))));
            // Anti-diagonal order needs explicit row-major endpoint tie rules.
            if (extension && _mm256_movemask_epi8(V::gt(score, V::set(std::max(0, best - 1))))) {
                alignas(32) C scores[V::lanes];
                _mm256_store_si256(reinterpret_cast<__m256i*>(scores), score);
                for (int lane = 0; lane < V::lanes; ++lane) {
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
            int v = valid_base(a) && valid_base(b) ? diag + (a == b ? 2 : tr ? -1 : -2) : V::neg;
            std::uint8_t state = 1;
            if (vv > v) {
                v = vv;
                state = 2;
            }
            if (hh > v) {
                v = hh;
                state = 3;
            }
            cur[r] = static_cast<C>(v);
            trace[offsets[d] + static_cast<std::size_t>(i - lo)] =
                state | (ie ? 4 : 0) | (de ? 8 : 0);
            if (extension && (v > best || (v == best && v > 0 && earlier(i, j, bi, bj)))) {
                best = v;
                bi = i;
                bj = j;
            }
        }
    }
    if (!extension) {
        best = ((m + n) & 1) ? d1[0] : d0[0];
        bi = m;
        bj = n;
    }
    int i = bi, j = bj, k = 0, state = 0;
    while (i > 0 || j > 0) {
        const std::uint8_t bits =
            i == 0   ? 3 | (j > 1 ? 8 : 0)
            : j == 0 ? 2 | (i > 1 ? 4 : 0)
                     : trace[offsets[i + j] + static_cast<std::size_t>(i - std::max(1, i + j - n))];
        if (state == 0)
            state = bits & 3;
        if (state == 1) {
            if (i < 1 || j < 1)
                return -2;
            ops[k++] = q[i - 1] == t[j - 1] ? '=' : 'X';
            --i;
            --j;
            state = 0;
        } else if (state == 2) {
            if (i < 1)
                return -3;
            ops[k++] = 'I';
            --i;
            state = (bits & 4) ? 2 : 0;
        } else if (state == 3) {
            if (j < 1)
                return -4;
            ops[k++] = 'D';
            --j;
            state = (bits & 8) ? 3 : 0;
        } else
            return -5;
    }
    std::reverse(ops, ops + k);
    ends[0] = 0;
    ends[1] = bi;
    ends[2] = 0;
    ends[3] = bj;
    ends[4] = best;
    return k;
}
}  // namespace
#endif

extern "C" int standalone_anchored_backend(int m, int n) {
#if defined(LIA_ANCHORED_AVX2)
    if (__builtin_cpu_supports("avx2") && m >= 8 && n >= 8) {
        if (m >= 16 && n >= 16 && std::int64_t(m) + n <= 30000)
            return 16;
        return 32;
    }
#endif
    (void)m;
    (void)n;
    return 0;
}
extern "C" int lia_anchored_dp(const char* q, int m, const char* t, int n, int extension, int* ends,
                               char* ops, int capacity) {
    if (m < 1 || n < 1 || std::int64_t(capacity) < std::int64_t(m) + n || extension < 0 ||
        extension > 1)
        return -1;
#if defined(LIA_ANCHORED_AVX2)
    const int backend = standalone_anchored_backend(m, n);
    if (backend == 16)
        return vector_kernel<Narrow>(q, m, t, n, extension, ends, ops);
    if (backend == 32)
        return vector_kernel<Wide>(q, m, t, n, extension, ends, ops);
#endif
    return standalone_anchored_scalar(q, m, t, n, extension, ends, ops, capacity);
}
