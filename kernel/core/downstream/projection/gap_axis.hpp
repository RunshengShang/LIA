#pragma once
#include <cstdint>
#include <vector>

// Catalog bins contain distinct supported 256-bp sub-bins on both axes.
// Skipping a densely supported interval is more costly than crossing a desert.
class GapAxis {
    static constexpr int width = 8192;
    std::vector<std::int64_t> prefix_;
    std::vector<unsigned char> rates_;

  public:
    template <class Winners> explicit GapAxis(const Winners& bins) : prefix_(bins.size() + 1) {
        rates_.reserve(bins.size());
        for (std::size_t i = 0; i < bins.size(); ++i) {
            const unsigned rate = 1 + bins[i].score;
            rates_.push_back(static_cast<unsigned char>(rate));
            prefix_[i + 1] = prefix_[i] + std::int64_t(width) * rate;
        }
    }

    std::int64_t operator()(int coordinate) const {
        const std::size_t bin = coordinate / width;
        const int offset = coordinate % width;
        return prefix_[bin] + (offset ? std::int64_t(offset) * rates_[bin] : 0);
    }
};
