#pragma once
#include "gap_axis.hpp"
#include <cstdlib>
#include <string_view>

namespace rawsynteny {
enum class WeightMode { original, reciprocal, sparse };

struct Occupancy {
    std::uint64_t total = 0, supported = 0;
    template <class Winners> explicit Occupancy(const Winners& winners) {
        for (const auto& bins : winners)
            for (const auto& bin : bins) {
                ++total;
                supported += bin.score != 0;
            }
    }
    bool at_least(std::uint64_t denominator) const {
        return total && supported * denominator >= total;
    }
};

inline WeightMode choose_weights(Occupancy q, Occupancy t, std::string_view tier) {
    if (tier == "Lite" || q.total < 128 || t.total < 128 || !q.at_least(64) || !t.at_least(64))
        return WeightMode::original;
    if (q.at_least(2) && t.at_least(2))
        return WeightMode::reciprocal;
    if (!q.at_least(8) && !t.at_least(8) && (q.at_least(16) || t.at_least(16)))
        return WeightMode::sparse;
    return WeightMode::original;
}
}  // namespace rawsynteny
