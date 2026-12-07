#pragma once
#include <cstdint>
#include <string_view>

namespace rawsynteny {
// Systematic sampling across columns, continuing across block boundaries so
// short blocks do not get a higher sampling probability than long blocks.
struct MismatchSample {
    int next = 0;
    std::int64_t informative = 0, mismatches = 0;

    void observe(std::string_view query, std::string_view target) {
        const int n = static_cast<int>(query.size());
        for (; next < n; next += 251) {
            const int q = query[next] | 32, t = target[next] | 32;
            auto called = [](int c) { return c == 'a' || c == 'c' || c == 'g' || c == 't'; };
            if (called(q) && called(t)) {
                ++informative;
                mismatches += q != t;
            }
        }
        next -= n;
    }
};
}  // namespace rawsynteny
