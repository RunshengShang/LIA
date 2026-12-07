#pragma once
#include <alignment/affine.hpp>
#include <engine/firstpass_search.hpp>
#include <type_traits>

// Exact fixed-origin HOXD extension. The scalar function remains authoritative
// for unsupported modes, dimensions, score ranges and instruction sets.
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#include <immintrin.h>
#define LIA_HOXD_TARGET __attribute__((target("avx2")))
#define LIA_HOXD_AVX2 1
#endif

namespace lia_hoxd_extension {
using competitive::Alignment;
using competitive::Config;
inline constexpr int negative = -1000000000;
inline constexpr int substitutions[25] = {
    91,   -114,  -31,  -123, -1000, -114, 100,   -125,  -31,   -1000, -31,   -125, 100,
    -114, -1000, -123, -31,  -114,  91,   -1000, -1000, -1000, -1000, -1000, -1000};
inline int lower_i(int d, int n, int band) {
    return std::max({1, d - n, (d - band + 1) / 2});
}
inline int upper_i(int d, int m, int band) {
    return std::min({m, d - 1, (d + band) / 2});
}
inline bool earlier(int i, int j, int bi, int bj) {
    return i < bi || (i == bi && j < bj);
}

#if defined(LIA_HOXD_AVX2)
LIA_HOXD_TARGET inline __m256i choose(__m256i old_value, __m256i new_value, __m256i mask) {
    return _mm256_blendv_epi8(old_value, new_value, mask);
}
LIA_HOXD_TARGET inline void trace8(std::uint8_t* out, __m256i bits) {
    auto words = _mm_packs_epi32(_mm256_castsi256_si128(bits), _mm256_extracti128_si256(bits, 1));
    _mm_storel_epi64(reinterpret_cast<__m128i*>(out), _mm_packus_epi16(words, _mm_setzero_si128()));
}

#include <alignment/firstpass_affine.inc>
template <bool fast, int fixed_band = 0>
LIA_HOXD_TARGET inline Alignment vector_extension_impl(std::string_view q, std::string_view t,
                                                       const Config& cfg) {
    const int m = fixed_band ? 128 : int(q.size()), n = fixed_band ? 128 : int(t.size()),
              band = fixed_band ? fixed_band
                                : cfg.band + (cfg.extension_fixed_band ? 0 : std::abs(m - n)),
              width = 2 * band + 1;
    Alignment out;
    if (std::int64_t(m + 1) * width > cfg.cell_budget)
        return out;
    using Code = std::conditional_t<fast, uint8_t, int>;
    using Codes = std::conditional_t<fixed_band != 0, std::array<Code, 128>, std::vector<Code>>;
    Codes qc, tc;
    if constexpr (!fixed_band) {
        qc.resize(m);
        tc.resize(n);
    }
    for (int i = 0; i < m; ++i) {
        int x = competitive::base(q[i]);
        qc[i] = fast ? (x < 0 ? 128 : 4 * x) : (x < 0 ? 4 : x);
    }
    for (int j = 0; j < n; ++j) {
        int x = competitive::base(t[j]);
        tc[n - 1 - j] = fast ? (x < 0 ? 128 : x) : (x < 0 ? 4 : x);
    }
    // Each parity holds all three states from the preceding same-parity
    // diagonal. M is not replaced by max(M,I,D): that changes gap semantics.
    using Row = std::conditional_t<fixed_band != 0, std::array<int, 129>, std::vector<int>>;
    std::array<Row, 2> mat, ins, del;
    for (int p = 0; p < 2; ++p) {
        if constexpr (fixed_band) {
            mat[p].fill(negative);
            ins[p].fill(negative);
            del[p].fill(negative);
        } else {
            mat[p].assign(n + 1, negative);
            ins[p].assign(n + 1, negative);
            del[p].assign(n + 1, negative);
        }
    }
    mat[0][n] = 0;
    using Trace =
        std::conditional_t<fixed_band != 0, std::array<uint8_t, 129 * (2 * fixed_band + 1)>,
                           std::vector<uint8_t>>;
    Trace trace;
    std::vector<size_t> dynamic_offsets;
    const FirstpassProbeLayout<fixed_band>* layout = nullptr;
    const size_t* offsets = nullptr;
    size_t total = 0;
    if constexpr (fixed_band) {
        static const FirstpassProbeLayout<fixed_band> fixed{};
        layout = &fixed;
        offsets = fixed.offset.data();
        total = fixed.total;
    } else {
        dynamic_offsets.resize(m + n + 1);
        offsets = dynamic_offsets.data();
        for (int d = 1; d <= m + n; ++d) {
            dynamic_offsets[d] = total;
            int lo = lower_i(d, n, band), hi = upper_i(d, m, band);
            if (hi >= lo)
                total += hi - lo + 1;
        }
        trace.resize(total, 255);
    }
    // The reference charges each visited row cell, including column zero.
    out.cells = std::int64_t(total) + std::min(m, band);
    const auto negv = _mm256_set1_epi32(negative), zero = _mm256_setzero_si256();
    const auto one = _mm256_set1_epi32(1), two = _mm256_set1_epi32(2);
    const auto four = _mm256_set1_epi32(4), thirtytwo = _mm256_set1_epi32(32);
    const auto goe = _mm256_set1_epi32(cfg.gap_open + cfg.gap_extend),
               ge = _mm256_set1_epi32(cfg.gap_extend);
    const auto increments = _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14);
    int peak = 0, bi = 0, bj = 0, bs = 0;
    for (int d = 1; d <= m + n; ++d) {
        auto* cm = mat[d & 1].data();
        auto* ci = ins[d & 1].data();
        auto* cd = del[d & 1].data();
        const auto* pm = mat[1 - (d & 1)].data();
        const auto* pi = ins[1 - (d & 1)].data();
        const auto* pd = del[1 - (d & 1)].data();
        const int lo = fixed_band ? layout->lo[d] : lower_i(d, n, band),
                  hi = fixed_band ? layout->hi[d] : upper_i(d, m, band);
        int i = lo;
        for (; i + 7 <= hi; i += 8) {
            const int j = d - i, r = n - j;
            const auto dm = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(cm + r + 1));
            const auto di = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ci + r + 1));
            const auto dd = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(cd + r + 1));
            auto best = dm, state = zero;
            auto take = _mm256_cmpgt_epi32(di, best);
            best = choose(best, di, take);
            state = choose(state, one, take);
            take = _mm256_cmpgt_epi32(dd, best);
            best = choose(best, dd, take);
            state = choose(state, two, take);
            __m256i sub;
            if constexpr (fast) {
                sub = firstpass_sub8(qc.data() + i - 1, tc.data() + r);
            } else {
                const auto qcode =
                    _mm256_loadu_si256(reinterpret_cast<const __m256i*>(qc.data() + i - 1));
                const auto tcode =
                    _mm256_loadu_si256(reinterpret_cast<const __m256i*>(tc.data() + r));
                const auto index =
                    _mm256_add_epi32(_mm256_add_epi32(qcode, _mm256_slli_epi32(qcode, 2)), tcode);
                sub = _mm256_i32gather_epi32(substitutions, index, 4);
            }
            const auto mm = _mm256_add_epi32(best, sub);
            const auto diff = _mm256_add_epi32(_mm256_set1_epi32(2 * i - d), increments);
            const auto outside_up = _mm256_cmpgt_epi32(_mm256_set1_epi32(1 - band), diff);
            const auto outside_left = _mm256_cmpgt_epi32(diff, _mm256_set1_epi32(band - 1));
            const auto um = choose(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(pm + r)),
                                   negv, outside_up);
            const auto ui = choose(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(pi + r)),
                                   negv, outside_up);
            const auto lm = choose(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(pm + r + 1)),
                                   negv, outside_left);
            const auto ld = choose(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(pd + r + 1)),
                                   negv, outside_left);
            const auto io = _mm256_sub_epi32(um, goe), ie = _mm256_sub_epi32(ui, ge);
            const auto go = _mm256_sub_epi32(lm, goe), de = _mm256_sub_epi32(ld, ge);
            const auto take_i = _mm256_cmpgt_epi32(ie, io), take_d = _mm256_cmpgt_epi32(de, go);
            const auto ii = choose(io, ie, take_i), ddel = choose(go, de, take_d);
            const auto bits =
                _mm256_or_si256(state, _mm256_or_si256(_mm256_and_si256(take_i, four),
                                                       _mm256_and_si256(take_d, thirtytwo)));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(cm + r), mm);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(ci + r), ii);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(cd + r), ddel);
            trace8(trace.data() + offsets[d] + i - lo, bits);
            best = mm;
            state = zero;
            take = _mm256_cmpgt_epi32(ii, best);
            best = choose(best, ii, take);
            state = choose(state, one, take);
            take = _mm256_cmpgt_epi32(ddel, best);
            best = choose(best, ddel, take);
            state = choose(state, two, take);
            if (_mm256_movemask_epi8(
                    _mm256_cmpgt_epi32(best, _mm256_set1_epi32(std::max(0, peak - 1))))) {
                alignas(32) int values[8], states[8];
                _mm256_store_si256(reinterpret_cast<__m256i*>(values), best);
                _mm256_store_si256(reinterpret_cast<__m256i*>(states), state);
                for (int k = 0; k < 8; ++k) {
                    int value = values[k], x = i + k, y = j - k;
                    if (value > peak || (value == peak && value > 0 && earlier(x, y, bi, bj))) {
                        peak = value;
                        bi = x;
                        bj = y;
                        bs = states[k];
                    }
                }
            }
        }
        for (; i <= hi; ++i) {
            const int j = d - i, r = n - j, diff = i - j;
            int parent = 0, diag = cm[r + 1];
            if (ci[r + 1] > diag) {
                parent = 1;
                diag = ci[r + 1];
            }
            if (cd[r + 1] > diag) {
                parent = 2;
                diag = cd[r + 1];
            }
            int sub;
            if constexpr (fast) {
                unsigned idx = qc[i - 1] | tc[r];
                sub = idx & 128 ? -1000 : firstpass_scores[idx];
            } else {
                sub = substitutions[qc[i - 1] * 5 + tc[r]];
            }
            const int mm = diag + sub;
            const int um = diff - 1 < -band ? negative : pm[r],
                      ui = diff - 1 < -band ? negative : pi[r];
            const int lm = diff + 1 > band ? negative : pm[r + 1],
                      ld = diff + 1 > band ? negative : pd[r + 1];
            const int io = um - cfg.gap_open - cfg.gap_extend, ie = ui - cfg.gap_extend,
                      go = lm - cfg.gap_open - cfg.gap_extend, de = ld - cfg.gap_extend;
            const int ii = std::max(io, ie), ddel = std::max(go, de);
            cm[r] = mm;
            ci[r] = ii;
            cd[r] = ddel;
            trace[offsets[d] + i - lo] =
                std::uint8_t(parent | (ie > io ? 4 : 0) | (de > go ? 32 : 0));
            int value = mm, state = 0;
            if (ii > value) {
                value = ii;
                state = 1;
            }
            if (ddel > value) {
                value = ddel;
                state = 2;
            }
            if (value > peak || (value == peak && value > 0 && earlier(i, j, bi, bj))) {
                peak = value;
                bi = i;
                bj = j;
                bs = state;
            }
        }
        // New boundaries must not overwrite a diagonal predecessor before
        // the interior reads it. Outside-band axis states are never read.
        if (d <= n && d <= band) {
            int r = n - d;
            cm[r] = ci[r] = negative;
            cd[r] = -cfg.gap_open - d * cfg.gap_extend;
        }
        if (d <= m && d <= band) {
            cm[n] = cd[n] = negative;
            ci[n] = -cfg.gap_open - d * cfg.gap_extend;
        }
    }
    out.score = peak;
    out.nq = bi;
    out.nt = bj;
    out.ops.reserve(bi + bj);
    int i = bi, j = bj, state = bs;
    while (i || j) {
        if (std::abs(i - j) > band)
            throw std::logic_error("SIMD trace escaped affine band");
        const auto bits = i == 0   ? std::uint8_t(j == 1 ? 0 : 32)
                          : j == 0 ? std::uint8_t(i == 1 ? 0 : 4)
                                   : trace[offsets[i + j] + i - lower_i(i + j, n, band)];
        if (bits == 255)
            throw std::logic_error("Unvisited SIMD affine trace");
        const int parent = (bits >> (2 * state)) & 3;
        if (state == 0) {
            if (!i || !j)
                throw std::logic_error("Invalid SIMD diagonal trace");
            out.ops += q[i - 1] == t[j - 1] && competitive::base(q[i - 1]) >= 0 ? '=' : 'X';
            --i;
            --j;
        } else if (state == 1) {
            if (!i)
                throw std::logic_error("Invalid SIMD insertion trace");
            out.ops += 'I';
            --i;
        } else {
            if (!j)
                throw std::logic_error("Invalid SIMD deletion trace");
            out.ops += 'D';
            --j;
        }
        state = parent;
    }
    std::reverse(out.ops.begin(), out.ops.end());
    out.completed = true;
    return out;
}
#include <alignment/certified_flank.hpp>
LIA_HOXD_TARGET inline Alignment vector_extension(std::string_view q, std::string_view t,
                                                  const Config& cfg) {
    Alignment proven;
    if (certify_diagonal(q, t, cfg, proven))
        return proven;
    if (!lia_search::engineering)
        return vector_extension_impl<false>(q, t, cfg);
    static const bool trial = [] {
        const char* value = std::getenv("LIA_FIRSTPASS_AFFINE");
        if (!value || std::string_view(value) == "0")
            return false;
        if (std::string_view(value) == "1")
            return true;
        throw std::invalid_argument("Expected LIA_FIRSTPASS_AFFINE 0 or 1");
    }();
    if (!trial)
        return vector_extension_impl<false>(q, t, cfg);
    // Equal lengths make the effective band cfg.band for either band policy.
    if (q.size() == 128 && t.size() == 128) {
        if (cfg.band == 12)
            return vector_extension_impl<true, 12>(q, t, cfg);
        if (cfg.band == 32)
            return vector_extension_impl<true, 32>(q, t, cfg);
    }
    return vector_extension_impl<true>(q, t, cfg);
}

#endif

inline bool supported(std::string_view q, std::string_view t, const Config& cfg, bool extension) {
#if defined(LIA_HOXD_AVX2)
    return extension && cfg.extension_xdrop < 0 && cfg.paired_prior == 0 && q.size() >= 8 &&
           t.size() >= 8 && q.size() <= 2048 && t.size() <= 2048 && cfg.band >= 0 &&
           cfg.band <= 4096 && cfg.gap_open >= 0 && cfg.gap_extend >= 0 && cfg.gap_open <= 100000 &&
           cfg.gap_extend <= 100000 && q != t && __builtin_cpu_supports("avx2");
#else
    (void)q;
    (void)t;
    (void)cfg;
    (void)extension;
    return false;
#endif
}
inline Alignment align(std::string_view q, std::string_view t, const Config& cfg,
                       bool extension = false) {
#if defined(LIA_HOXD_AVX2)
    if (supported(q, t, cfg, extension))
        return vector_extension(q, t, cfg);
#endif
    return competitive::align(q, t, cfg, extension);
}
}  // namespace lia_hoxd_extension
