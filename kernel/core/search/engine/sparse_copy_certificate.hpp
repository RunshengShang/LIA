#pragma once

#if __has_include(<engine/two_block_certificate.hpp>)
#include <engine/two_block_certificate.hpp>
#else
#include <engine/two_block_certificate.hpp>
#endif

namespace lia_sparse_copy {

using lia_two_block::base;
using lia_two_block::Block;

struct Match {
    std::vector<Block> primary;
    Block copy;
    int substitutions, ambiguous_breakpoints;
};

struct Diagonal {
    int offset, first, end;
    bool reverse;
};
struct Vote {
    int offset, q;
    bool reverse;
};

// A unique location on the longer sequence may be observed at two locations
// on the shorter sequence. Retain both query observations for copy discovery.
inline std::vector<Diagonal> diagonals(std::string_view shorter, std::string_view longer) {
    constexpr int k = 21, stride = 32;
    constexpr std::uint64_t word_mask = (std::uint64_t(1) << (2 * k)) - 1;
    struct Slot {
        std::uint64_t key = UINT64_MAX;
        int target = -1;
        bool reverse = false, multiple_targets = false;
    };
    std::size_t size = 8;
    while (size < 4 * (shorter.size() / stride + 1))
        size *= 2;
    std::vector<Slot> table(size);
    auto slot = [&](std::uint64_t key) -> Slot& {
        const auto hash = (key ^ (key >> k)) * 0x9E3779B97F4A7C15ULL;
        auto i = (hash >> 32) & (size - 1);
        while (table[i].key != UINT64_MAX && table[i].key != key)
            i = (i + 1) & (size - 1);
        return table[i];
    };
    for (int x = 0; x + k <= int(shorter.size()); x += stride) {
        std::uint64_t key = 0;
        unsigned alphabet = 0;
        for (int j = 0; j < k; ++j) {
            const int code = base(shorter[x + j]);
            if (code < 0)
                return {};
            key = (key << 2) | code;
            alphabet |= 1u << code;
        }
        if (__builtin_popcount(alphabet) < 3)
            continue;
        slot(key).key = key;
    }
    auto hit = [&](std::uint64_t key, int pos, bool reverse) {
        auto& row = slot(key);
        if (row.key != key)
            return;
        if (row.target >= 0)
            row.multiple_targets = true;
        else {
            row.target = pos;
            row.reverse = reverse;
        }
    };
    std::uint64_t forward = 0, reverse = 0;
    const int nb = int(longer.size());
    for (int y = 0; y < nb; ++y) {
        const int code = base(longer[y]);
        if (code < 0)
            return {};
        forward = ((forward << 2) | code) & word_mask;
        reverse = (reverse >> 2) | (std::uint64_t(3 - code) << (2 * (k - 1)));
        if (y + 1 < k)
            continue;
        hit(forward, y + 1 - k, false);
        hit(reverse, nb - 1 - y, true);
    }
    // Once a sampled key has a unique target, revisit all of its occurrences
    // on the shorter axis. Two copies can have different sampling phases.
    std::vector<Vote> votes;
    forward = 0;
    for (int x = 0; x < int(shorter.size()); ++x) {
        const int code = base(shorter[x]);
        if (code < 0)
            return {};
        forward = ((forward << 2) | code) & word_mask;
        if (x + 1 < k)
            continue;
        const auto& row = slot(forward);
        if (row.target < 0 || row.multiple_targets)
            continue;
        const int pos = x + 1 - k;
        votes.push_back({row.target - pos, pos, row.reverse});
        if (votes.size() > shorter.size() / 4)
            return {};
    }
    std::sort(votes.begin(), votes.end(), [](auto a, auto b) {
        return std::tie(a.reverse, a.offset, a.q) < std::tie(b.reverse, b.offset, b.q);
    });
    std::vector<Diagonal> supported;
    for (std::size_t i = 0; i < votes.size();) {
        auto end = i + 1;
        while (end < votes.size() && votes[end].reverse == votes[i].reverse &&
               votes[end].offset == votes[i].offset)
            ++end;
        for (auto first = i; first < end;) {
            auto stop = first + 1;
            while (stop < end && votes[stop].q - votes[stop - 1].q <= 512)
                ++stop;
            const int span = votes[stop - 1].q + k - votes[first].q;
            if (stop - first >= 8 && span >= 384) {
                if (int(stop - first) * stride * 2 < span)
                    return {};
                supported.push_back({votes[first].offset, votes[first].q, votes[stop - 1].q + k,
                                     votes[first].reverse});
            }
            first = stop;
        }
        i = end;
    }
    return supported;
}

inline std::optional<Match> find(std::string_view q, std::string_view t,
                                 const char** rejection = nullptr) {
    const bool swap = q.size() > t.size();
    const auto a = swap ? t : q, b = swap ? q : t;
    if (rejection)
        *rejection = "length";
    if (a.size() < 8192 || b.size() > 2000000 || b.size() < a.size() + a.size() / 4)
        return {};
    const int na = int(a.size()), nb = int(b.size());
    auto lines = diagonals(a, b);
    if (rejection)
        *rejection = "diagonals";
    if (lines.size() < 4 || lines.size() > 8)
        return {};
    std::sort(lines.begin(), lines.end(), [](auto x, auto y) { return x.first < y.first; });
    const bool reverse = lines.front().reverse;
    if (lines.front().first > 256 || lines.back().end < na - 256 || lines.front().offset != 0 ||
        lines.back().offset != nb - na)
        return {};
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const auto& r = lines[i];
        if (r.reverse != reverse ||
            (i && (lines[i - 1].end > r.first || r.first - lines[i - 1].end > 512)))
            return {};
    }

    auto equal = [&](int x, int offset) {
        const int u = x + offset;
        const char letter = b[reverse ? nb - 1 - u : u];
        const int right = base(letter);
        return right >= 0 && base(a[x]) >= 0 && a[x] == (reverse ? "TGCA"[right] : letter);
    };
    if (rejection)
        *rejection = "breakpoint";
    std::vector<std::vector<int>> cut_options{{0}};
    int ambiguous = 0;
    for (std::size_t i = 1; i < lines.size(); ++i) {
        const auto& left = lines[i - 1];
        const auto& right = lines[i];
        const int lo = std::max({left.end, -right.offset, -left.offset});
        const int hi = std::min({right.first, nb - left.offset, nb - right.offset});
        if (lo > hi)
            return {};
        int score = 0;
        for (int x = lo; x < hi; ++x)
            score += !equal(x, right.offset);
        int best = score;
        std::vector<int> cuts{lo};
        for (int x = lo; x < hi; ++x) {
            score += int(!equal(x, left.offset)) - int(!equal(x, right.offset));
            if (score < best) {
                best = score;
                cuts.clear();
            }
            if (score == best)
                cuts.push_back(x + 1);
        }
        if (cuts.back() - cuts.front() > 8)
            return {};
        ambiguous += cuts.size() > 1;
        cut_options.push_back(std::move(cuts));
    }
    cut_options.push_back({na});
    std::vector<int> cuts;
    for (const auto& options : cut_options)
        cuts.push_back(options.front());

    if (rejection)
        *rejection = "copy_geometry";
    std::optional<std::size_t> copy;
    std::vector<int> chosen_cuts;
    for (std::size_t i = 1; i + 1 < lines.size(); ++i) {
        // The copy occupies a gap between two contiguous positions on the
        // longer axis. Compare the two breakpoint ties jointly at that gap.
        for (int left : cut_options[i])
            for (int right : cut_options[i + 1]) {
                if (right - left < 1024 ||
                    left + lines[i - 1].offset != right + lines[i + 1].offset)
                    continue;
                auto bounds = cuts;
                bounds[i] = left;
                bounds[i + 1] = right;
                const int from = left + lines[i].offset, to = right + lines[i].offset;
                int prior_end = 0, copy_source = 0;
                const auto junction = left + lines[i - 1].offset;
                bool ordered = true;
                for (std::size_t j = 0; j < lines.size(); ++j) {
                    if (j == i)
                        continue;
                    const int start = bounds[j] + lines[j].offset,
                              end = bounds[j + 1] + lines[j].offset;
                    if (start < prior_end || end <= start || end > nb) {
                        ordered = false;
                        break;
                    }
                    copy_source +=
                        start <= from && to <= end && (to <= junction || junction <= from);
                    prior_end = end;
                }
                if (!ordered || copy_source != 1 || prior_end != nb)
                    continue;
                if (copy && *copy != i)
                    return {};
                if (!copy) {
                    copy = i;
                    chosen_cuts = std::move(bounds);
                }
            }
    }
    if (!copy)
        return {};

    if (rejection)
        *rejection = "substitutions";
    int differences = 0;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        for (int start = chosen_cuts[i]; start < chosen_cuts[i + 1]; start += 128) {
            const int end = std::min(chosen_cuts[i + 1], start + 128);
            int errors = 0;
            for (int x = start; x < end; ++x) {
                const int u = x + lines[i].offset;
                if (u < 0 || u >= nb || base(a[x]) < 0)
                    return {};
                errors += !equal(x, lines[i].offset);
            }
            if (errors > std::max(2, (end - start) / 14))
                return {};
            differences += errors;
        }
    }
    if (differences * 100 > na * 2)
        return {};

    Match result{{}, {}, differences, ambiguous};
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const int start = chosen_cuts[i], end = chosen_cuts[i + 1], d = lines[i].offset;
        const int lo = reverse ? nb - end - d : start + d, hi = reverse ? nb - start - d : end + d;
        const Block block =
            swap ? Block{lo, hi, start, end, reverse} : Block{start, end, lo, hi, reverse};
        if (i == *copy)
            result.copy = block;
        else
            result.primary.push_back(block);
    }
    std::sort(result.primary.begin(), result.primary.end(),
              [](auto x, auto y) { return x.query_start < y.query_start; });
    if (rejection)
        *rejection = "none";
    return result;
}

}  // namespace lia_sparse_copy
