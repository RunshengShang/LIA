#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

namespace lia_two_block {

struct Block {
    int query_start, query_end, target_start, target_end;
    bool reverse;
};

struct Match {
    std::array<Block, 2> blocks;
    int substitutions, breakpoint_width;
};

inline int base(char c) {
    switch (c) {
    case 'A':
        return 0;
    case 'C':
        return 1;
    case 'G':
        return 2;
    case 'T':
        return 3;
    default:
        return -1;
    }
}

struct Vote {
    int offset, position;
    bool reverse;
};
struct Diagonal {
    int offset, votes, first, last;
    bool reverse;
};

// The shorter sequence supplies sparse exact seed keys. A hit on either
// strand is eligible only if the key occurs once in the sampled short axis
// and once in the entire longer sequence on either strand.
inline std::optional<Match> find(std::string_view q, std::string_view t,
                                 const char** rejection = nullptr) {
    constexpr int k = 21, stride = 32, block_min = 2048;
    constexpr std::uint64_t key_mask = (std::uint64_t(1) << (2 * k)) - 1;
    constexpr std::uint32_t empty = std::numeric_limits<std::uint32_t>::max();
    const bool transpose = t.size() < q.size();
    const auto a = transpose ? t : q;
    const auto b = transpose ? q : t;
    if (rejection)
        *rejection = "length";
    if (a.size() < 8192 || b.size() > 2000000 || b.size() < a.size() + a.size() / 4)
        return {};
    const int na = int(a.size()), nb = int(b.size()), gap = nb - na;

    struct Slot {
        std::uint64_t key = UINT64_MAX;
        std::uint32_t position = empty;
        std::uint32_t longer_position = empty;
        bool reverse = false;
        bool repeated_longer = false;
    };
    std::size_t capacity = 8;
    while (capacity < 4 * (a.size() / stride + 1))
        capacity *= 2;
    std::vector<Slot> slots(capacity);
    const auto mask = capacity - 1;
    auto lookup = [&](std::uint64_t key) -> Slot& {
        auto hash = (key ^ (key >> 21)) * 0x9E3779B97F4A7C15ULL;
        auto i = std::size_t(hash >> 32) & mask;
        while (slots[i].key != UINT64_MAX && slots[i].key != key)
            i = (i + 1) & mask;
        return slots[i];
    };
    // Every candidate must account for all bases on both axes. Ambiguous or
    // masked input stays on the existing alignment path.
    if (rejection)
        *rejection = "ambiguous_base";
    if (std::any_of(a.begin(), a.end(), [](char c) { return base(c) < 0; }))
        return {};
    for (int x = 0; x + k <= na; x += stride) {
        std::uint64_t key = 0;
        unsigned alphabet = 0;
        for (int j = 0; j < k; ++j) {
            const int code = base(a[x + j]);
            key = (key << 2) | code;
            alphabet |= 1u << code;
        }
        if (__builtin_popcount(alphabet) < 3)
            continue;
        auto& slot = lookup(key);
        if (slot.key == key)
            slot.position = empty;
        else {
            slot.key = key;
            slot.position = std::uint32_t(x);
        }
    }
    std::uint64_t forward = 0, reverse = 0;
    auto hit = [&](std::uint64_t key, int y, bool strand) {
        auto& slot = lookup(key);
        if (slot.key != key || slot.position == empty)
            return;
        if (slot.longer_position != empty)
            slot.repeated_longer = true;
        else {
            slot.longer_position = std::uint32_t(y);
            slot.reverse = strand;
        }
    };
    for (int y = 0; y < nb; ++y) {
        const int code = base(b[y]);
        if (code < 0)
            return {};
        forward = ((forward << 2) | code) & key_mask;
        reverse = (reverse >> 2) | (std::uint64_t(3 - code) << (2 * (k - 1)));
        if (y + 1 < k)
            continue;
        hit(forward, y + 1 - k, false);
        hit(reverse, nb - 1 - y, true);
    }
    std::vector<Vote> votes;
    for (const auto& slot : slots) {
        if (slot.position == empty || slot.longer_position == empty || slot.repeated_longer)
            continue;
        votes.push_back(
            {int(slot.longer_position) - int(slot.position), int(slot.position), slot.reverse});
    }
    std::sort(votes.begin(), votes.end(), [](const auto& x, const auto& y) {
        return std::tie(x.reverse, x.offset, x.position) <
               std::tie(y.reverse, y.offset, y.position);
    });
    std::vector<Diagonal> supported;
    for (std::size_t i = 0; i < votes.size();) {
        auto j = i + 1;
        while (j < votes.size() && votes[j].reverse == votes[i].reverse &&
               votes[j].offset == votes[i].offset)
            ++j;
        if (j - i >= 4)
            supported.push_back({votes[i].offset, int(j - i), votes[i].position,
                                 votes[j - 1].position, votes[i].reverse});
        i = j;
    }
    if (rejection)
        *rejection = "diagonal_count";
    if (supported.size() != 2)
        return {};
    const auto left = supported[0], right = supported[1];
    if (rejection)
        *rejection = "two_end_diagonals";
    if (left.reverse != right.reverse || left.offset != 0 || right.offset != gap)
        return {};
    if (left.first >= block_min || right.last + k < na - block_min)
        return {};
    if (left.last + k > right.first || right.first - left.last - k > 512)
        return {};
    if (left.votes < std::max(16, (left.last - left.first) / (2 * stride)) ||
        right.votes < std::max(16, (right.last - right.first) / (2 * stride)))
        return {};

    auto equal = [&](int x, int offset) {
        const int y = x + offset;
        if (!left.reverse)
            return a[x] == b[y];
        return a[x] == "TGCA"[base(b[nb - 1 - y])];
    };
    // Restrict the breakpoint to the gap between trusted exact seed runs.
    // At most eight positions may have multiple equally scoring placements.
    // A short microhomology tie emits the leftmost cut on the shorter axis.
    const int lo = std::max(block_min, left.last + k);
    const int hi = std::min(na - block_min, right.first);
    if (rejection)
        *rejection = "breakpoint";
    if (lo > hi)
        return {};
    int cost = 0;
    for (int x = lo; x < hi; ++x)
        cost += !equal(x, gap);
    int best = cost, cut = lo, last_cut = lo;
    for (int x = lo; x < hi; ++x) {
        cost += int(!equal(x, 0)) - int(!equal(x, gap));
        if (cost < best) {
            best = cost;
            cut = last_cut = x + 1;
        } else if (cost == best)
            last_cut = x + 1;
    }
    if (rejection)
        *rejection = "tied_breakpoint";
    if (last_cut - cut > 8)
        return {};

    int differences = 0;
    if (rejection)
        *rejection = "substitutions";
    for (const auto& range : {std::array<int, 3>{0, cut, 0}, std::array<int, 3>{cut, na, gap}}) {
        for (int start = range[0]; start < range[1]; start += 128) {
            const int end = std::min(start + 128, range[1]);
            int errors = 0;
            for (int x = start; x < end; ++x)
                errors += !equal(x, range[2]);
            if (errors > std::max(2, (end - start) / 16))
                return {};
            differences += errors;
        }
    }
    if (differences * 100 > na * 2)
        return {};

    auto block = [&](int begin, int end, int offset) {
        const int y0 = left.reverse ? nb - end - offset : begin + offset;
        const int y1 = left.reverse ? nb - begin - offset : end + offset;
        if (transpose)
            return Block{y0, y1, begin, end, left.reverse};
        return Block{begin, end, y0, y1, left.reverse};
    };
    Match match{{block(0, cut, 0), block(cut, na, gap)}, differences, last_cut - cut};
    if (match.blocks[1].query_start < match.blocks[0].query_start)
        std::swap(match.blocks[0], match.blocks[1]);
    if (rejection)
        *rejection = "none";
    return match;
}

}  // namespace lia_two_block
