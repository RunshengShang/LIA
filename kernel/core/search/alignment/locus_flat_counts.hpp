#pragma once
#include <alignment/affine.hpp>
#include <cstdlib>

namespace lia_locus_counts {
// Canonical words contain at most 30 bits (seed lengths 1..15). Pack the
// saturated count in the two spare bits: zero is empty, one/two are occupied.
// There is no iteration over this table; only exact 0/1/multiple predicates.
class Counts {
    static constexpr std::uint32_t key_mask = (1U << 30) - 1, count_unit = 1U << 30;
    bool flat_;
    competitive::Counts legacy_;
    std::vector<std::uint32_t> slots_;
    std::size_t mask_ = 0;
    static std::uint32_t hash(std::uint32_t x) {
        x ^= x >> 16;
        x *= 0x7feb352dU;
        x ^= x >> 15;
        x *= 0x846ca68bU;
        return x ^ (x >> 16);
    }

  public:
    explicit Counts(const std::vector<std::uint32_t>& keys,
                    bool flat = std::getenv("LIA_NO_LOCUS_FLAT_COUNTS") == nullptr)
        : flat_(flat) {
        if (!flat_) {
            legacy_ = competitive::frequencies(keys);
            return;
        }
        if (keys.size() > std::size_t(INT32_MAX))
            throw std::invalid_argument("Canonical count coordinate range");
        std::size_t capacity = 8;
        while (capacity < keys.size() * 2)
            capacity *= 2;
        slots_.resize(capacity);
        mask_ = capacity - 1;
        for (auto key : keys) {
            if (key == UINT32_MAX)
                continue;
            if (key > key_mask)
                throw std::invalid_argument("Canonical count key exceeds 30 bits");
            auto i = std::size_t(hash(key)) & mask_;
            while (slots_[i] && (slots_[i] & key_mask) != key)
                i = (i + 1) & mask_;
            auto& slot = slots_[i];
            if (!slot)
                slot = key | count_unit;
            else if ((slot >> 30) == 1)
                slot += count_unit;
        }
    }
    unsigned count(std::uint32_t key) const {
        if (key == UINT32_MAX)
            return 0;
        if (!flat_) {
            auto it = legacy_.find(key);
            return it == legacy_.end() ? 0 : it->second;
        }
        if (key > key_mask)
            throw std::invalid_argument("Canonical count key exceeds 30 bits");
        auto i = std::size_t(hash(key)) & mask_;
        while (slots_[i]) {
            if ((slots_[i] & key_mask) == key)
                return slots_[i] >> 30;
            i = (i + 1) & mask_;
        }
        return 0;
    }
};
}  // namespace lia_locus_counts
