#pragma once
#include <cstdint>

namespace standalone_anchored_detail {
// The accepted sum can equal INT_MAX. Widen the iteration state and sentinel
// so the increment after the final diagonal cannot overflow a signed int.
struct Diagonals {
    struct Iterator {
        std::int64_t value;
        int operator*() const {
            return static_cast<int>(value);
        }
        Iterator& operator++() {
            ++value;
            return *this;
        }
        bool operator!=(Iterator other) const {
            return value != other.value;
        }
    };
    std::int64_t first, limit;
    Iterator begin() const {
        return {first};
    }
    Iterator end() const {
        return {limit};
    }
};
inline Diagonals diagonal_range(int last, int first = 2) {
    return {first, std::int64_t(last) + 1};
}
}  // namespace standalone_anchored_detail
// Fixed-origin affine alignment, preserving the original exact C ABI.
// extension=0 selects the fixed end; extension=1 selects the first row-major
// endpoint with the highest strictly positive score, or the empty extension.
extern "C" int lia_anchored_dp(const char* q, int m, const char* t, int n, int extension, int* ends,
                               char* ops, int capacity);

// Diagnostic: 0=scalar, 16=AVX2 with int16 lanes, 32=AVX2 with int32 lanes.
extern "C" int standalone_anchored_backend(int m, int n);
