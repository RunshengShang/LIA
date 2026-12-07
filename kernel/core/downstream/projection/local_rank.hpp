#pragma once
#include <algorithm>
#include <cstdint>

namespace local_evidence {
// Raw row scores and the collinear DP are in the same score units. Keep the
// row's own score linear. Each successive doubling of inherited chain support
// adds one band of evidence, so a distant chromosome-wide chain cannot win a
// local endpoint solely by accumulating more unrelated sequence.
inline std::int64_t inherited(std::int64_t x) {
    constexpr std::int64_t band = 8192;
    if (x <= band)
        return x;
    const auto units = static_cast<unsigned long long>(x / band);
    const int level = 63 - __builtin_clzll(units);
    const auto base = band << level;
    return band * (level + 1) + ((x - base) >> level);
}
}  // namespace local_evidence
