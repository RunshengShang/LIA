#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <new>
#include <vector>

namespace lia_coding_keys {
// All 32 key bits participate, including the reduced-alphabet flag. Stable
// passes preserve the original frame/position order among equal keys.
// Return the explicit scratch upper bound for diagnostic memory accounting.
template <class T, class Key>
std::size_t stable_sort(std::vector<T>& values, Key key,
                        std::size_t scratch_limit = 64U * 1024U * 1024U) {
    auto standard = [&] {
        std::stable_sort(values.begin(), values.end(),
                         [&](const T& a, const T& b) { return key(a) < key(b); });
    };
    if (values.size() < 2048 || values.size() > scratch_limit / sizeof(T)) {
        standard();
        return 0;
    }
    std::uint32_t varying = 0, first = key(values.front());
    for (const auto& value : values)
        varying |= std::uint32_t(key(value)) ^ first;
    if (!varying)
        return 0;
    std::vector<T> scratch;
    try {
        scratch.resize(values.size());
    } catch (const std::bad_alloc&) {
        standard();
        return 0;
    }
    std::array<std::size_t, 2048> positions;
    for (unsigned shift = 0; shift < 32; shift += 11) {
        if (!((varying >> shift) & 2047U))
            continue;
        positions.fill(0);
        for (const auto& value : values)
            ++positions[(std::uint32_t(key(value)) >> shift) & 2047U];
        std::size_t offset = 0;
        for (auto& count : positions) {
            auto size = count;
            count = offset;
            offset += size;
        }
        for (const auto& value : values)
            scratch[positions[(std::uint32_t(key(value)) >> shift) & 2047U]++] = value;
        values.swap(scratch);
    }
    return values.size() * sizeof(T) + sizeof(positions);
}
}  // namespace lia_coding_keys
