// Scores for eight consecutive canonical matches/mismatches. The maximum
// recovery after a drop of 15 is 14 in the remaining seven positions, so
// an eight-position summary preserves the earliest peak even on the last block.
struct FlankBlock {
    int8_t sum, highest, earliest, lowest, drawdown;
};

inline constexpr auto flank_blocks = [] {
    std::array<std::array<FlankBlock, 256>, 2> table{};
    for (int reverse = 0; reverse < 2; ++reverse)
        for (int mask = 0; mask < 256; ++mask) {
            int sum = 0, highest = 0, earliest = 0, lowest = 0, drawdown = 0;
            for (int i = 0; i < 8; ++i) {
                sum += (mask & (1 << (reverse ? 7 - i : i))) ? 2 : -3;
                if (sum > highest) {
                    highest = sum;
                    earliest = i + 1;
                }
                lowest = std::min(lowest, sum);
                drawdown = std::max(drawdown, highest - sum);
            }
            table[reverse][mask] = {int8_t(sum), int8_t(highest), int8_t(earliest), int8_t(lowest),
                                    int8_t(drawdown)};
        }
    return table;
}();

inline unsigned flank_mask(const char* q, const char* t) {
    auto a = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(q));
    auto b = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(t));
    auto is = [&](char c) { return _mm_cmpeq_epi8(a, _mm_set1_epi8(c)); };
    auto clear = _mm_or_si128(_mm_or_si128(is('A'), is('C')), _mm_or_si128(is('G'), is('T')));
    return _mm_movemask_epi8(_mm_and_si128(clear, _mm_cmpeq_epi8(a, b))) & 255;
}
