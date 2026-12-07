#pragma once
#include <algorithm>
#include <cstdint>
namespace lia_fill_budget {
struct Counts {
    uint64_t calls = 0, query_bp = 0, target_bp = 0, extensions = 0, capped_calls = 0,
             max_extensions = 0;
};
inline thread_local Counts* current = nullptr;
class Window {
    Counts* counts;
    uint32_t used = 0, limit;

  public:
    Window(size_t q, size_t t) : counts(current), limit(uint32_t(32 + (q + t + 63) / 64)) {
        if (counts) {
            ++counts->calls;
            counts->query_bp += q;
            counts->target_bp += t;
        }
    }
    bool allow() {
        if (!counts)
            return true;
        if (used == limit) {
            ++counts->capped_calls;
            return false;
        }
        ++used;
        ++counts->extensions;
        counts->max_extensions = std::max<uint64_t>(counts->max_extensions, used);
        return true;
    }
};
}  // namespace lia_fill_budget
