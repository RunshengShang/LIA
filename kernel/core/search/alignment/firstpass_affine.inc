// Included inside lia_hoxd_extension, with the native AVX2 gate active.
inline constexpr int8_t firstpass_scores[16] = {
    91, -114, -31, -123, -114, 100, -125, -31,
    -31, -125, 100, -114, -123, -31, -114, 91
};

LIA_HOXD_TARGET inline __m256i firstpass_sub8(const uint8_t* query, const uint8_t* target) {
    const auto q = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(query));
    const auto t = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(target));
    const auto index = _mm_or_si128(q, t);
    const auto scores = _mm_shuffle_epi8(
        _mm_loadu_si128(reinterpret_cast<const __m128i*>(firstpass_scores)), index);
    // A high lookup bit gives zero for either unknown symbol. The score of
    // every canonical pair is nonzero, so zero identifies exactly those lanes.
    auto values = _mm256_cvtepi8_epi32(scores);
    auto invalid = _mm256_cmpeq_epi32(values, _mm256_setzero_si256());
    return _mm256_or_si256(values, _mm256_and_si256(invalid, _mm256_set1_epi32(-1000)));
}

template<int B> struct FirstpassProbeLayout {
    std::array<size_t, 257> offset{};
    std::array<uint8_t, 257> lo{}, hi{};
    size_t total = 0;
    FirstpassProbeLayout() {
        for (int d = 1; d <= 256; ++d) {
            const int lower = lower_i(d, 128, B), upper = upper_i(d, 128, B);
            offset[d] = total;
            lo[d] = uint8_t(lower);
            hi[d] = uint8_t(upper);
            if (upper >= lower) total += upper - lower + 1;
        }
    }
};
