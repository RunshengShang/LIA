#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>

namespace lia_query_shared {
// Input is sorted and remains alive throughout this object's lifetime.
// UINT32_MAX is already an invalid seed key in both coding-key encodings.
// No frequency cap is applied: all occurrences of a present key must survive.
class Membership {
    const std::vector<std::uint32_t>& keys_;
    std::unique_ptr<std::uint32_t[]> slots_;
    std::size_t capacity_ = 0, unique_ = 0;
    static std::uint32_t hash(std::uint32_t x) {
        x ^= x >> 16;
        x *= 0x7feb352dU;
        x ^= x >> 15;
        x *= 0x846ca68bU;
        return x ^ (x >> 16);
    }

  public:
    explicit Membership(const std::vector<std::uint32_t>& sorted_keys,
                        std::size_t byte_limit = 16U * 1024U * 1024U)
        : keys_(sorted_keys) {
        std::uint32_t previous = UINT32_MAX;
        for (auto key : keys_)
            if (key != UINT32_MAX && key != previous) {
                ++unique_;
                previous = key;
            }
        if (!unique_)
            return;
        const auto maximum = byte_limit / sizeof(std::uint32_t);
        std::size_t capacity = 16;
        if (capacity > maximum)
            return;
        while (unique_ > capacity / 2) {
            if (capacity > maximum / 2)
                return;
            capacity *= 2;
        }
        // Failure leaves an exact binary-search fallback over the same keys.
        auto slots = std::unique_ptr<std::uint32_t[]>(new (std::nothrow) std::uint32_t[capacity]);
        if (!slots)
            return;
        std::fill_n(slots.get(), capacity, UINT32_MAX);
        previous = UINT32_MAX;
        for (auto key : keys_)
            if (key != UINT32_MAX && key != previous) {
                auto i = std::size_t(hash(key)) & (capacity - 1);
                while (slots[i] != UINT32_MAX)
                    i = (i + 1) & (capacity - 1);
                slots[i] = key;
                previous = key;
            }
        capacity_ = capacity;
        slots_ = std::move(slots);
    }
    bool contains(std::uint32_t key) const {
        if (key == UINT32_MAX || !unique_)
            return false;
        if (!slots_)
            return std::binary_search(keys_.begin(), keys_.end(), key);
        auto i = std::size_t(hash(key)) & (capacity_ - 1);
        while (slots_[i] != UINT32_MAX) {
            if (slots_[i] == key)
                return true;
            i = (i + 1) & (capacity_ - 1);
        }
        return false;
    }
    std::size_t explicit_bytes() const {
        return capacity_ * sizeof(std::uint32_t);
    }
    std::size_t unique_keys() const {
        return unique_;
    }
    bool hashed() const {
        return bool(slots_);
    }
};
}  // namespace lia_query_shared
