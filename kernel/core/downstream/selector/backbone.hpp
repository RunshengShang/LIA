#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace continuity {
// Coordinates are half open. The query increases on its forward strand.
// The target increases in the orientation of the alignment on either strand.
struct Block {
    int q, t, length, target, reverse, support = 0;
};
struct Settings {
    int opening = 1000, skip_cost = 3, max_gap = 100000, lookback = 96, orphan_bp = 0;
    int secondary_open = 0, secondary_skip = 2;
};
struct Assignment {
    // Negative means an incompatible block inside a selected path; zero means
    // an independent original block. Positive IDs identify supported paths.
    std::vector<int> path;
};

inline int gap_cost(int q, int t) {
    // Small indels are common within an alignment. Across larger gaps charge
    // for both distance and asymmetry without rewarding the gap as alignment.
    auto levels = [](int value) {
        int count = 0;
        for (int bins = value / 64; bins; bins >>= 1)
            ++count;
        return count;
    };
    return 3 * (levels(std::max(q, t)) + levels(std::abs(q - t)));
}

inline Assignment choose(const std::vector<Block>& blocks, const Settings& cfg) {
    const int n = static_cast<int>(blocks.size());
    std::vector<std::int64_t> bases(n + 1), closed(n + 1), open(n);
    std::vector<int> previous(n, -1);
    std::vector<bool> closes(n);
    std::map<std::pair<int, int>, std::vector<int>> history;
    for (int i = 0; i < n; ++i) {
        const auto& b = blocks[i];
        if (i && b.q < blocks[i - 1].q + blocks[i - 1].length)
            throw std::runtime_error("Expected a non-overlapping one-to-one query projection");
        bases[i + 1] = bases[i] + b.length;
        open[i] = closed[i] + b.length - cfg.opening;
        auto& group = history[{b.target, b.reverse}];
        int inspected = 0;
        for (auto it = group.rbegin(); it != group.rend() && inspected < cfg.lookback;
             ++it, ++inspected) {
            const int j = *it;
            const auto& a = blocks[j];
            const int qgap = b.q - a.q - a.length;
            if (qgap > cfg.max_gap)
                break;
            // Earlier predecessors cannot have a larger prefix optimum or
            // skip fewer observed bases. A strict tie already favors the
            // most recent predecessor, so this bound also preserves ties.
            const auto skipped = bases[i] - bases[j + 1];
            if (closed[j + 1] + b.length - cfg.skip_cost * skipped <= open[i])
                break;
            const int tgap = b.t - a.t - a.length;
            if (tgap < 0 || tgap > cfg.max_gap)
                continue;
            const auto score = open[j] + b.length - cfg.skip_cost * skipped - gap_cost(qgap, tgap);
            if (score > open[i]) {
                open[i] = score;
                previous[i] = j;
            }
        }
        group.push_back(i);
        closes[i] = open[i] > closed[i];
        closed[i + 1] = std::max(closed[i], open[i]);
    }
    Assignment result{std::vector<int>(n)};
    int id = 0;
    for (int i = n - 1; i >= 0;) {
        if (!closes[i]) {
            --i;
            continue;
        }
        ++id;
        result.path[i] = id;
        while (previous[i] >= 0) {
            const int j = previous[i];
            std::fill(result.path.begin() + j + 1, result.path.begin() + i, -1);
            result.path[j] = id;
            i = j;
        }
        --i;
    }
    // Test local chains in the unclaimed regions between the long paths.
    // These paths cannot cut an already selected backbone.
    if (cfg.secondary_open > 0) {
        auto local = cfg;
        local.opening = cfg.secondary_open;
        local.skip_cost = cfg.secondary_skip;
        if (cfg.secondary_skip == 0)
            local.max_gap = std::min(cfg.max_gap, 10000);
        local.orphan_bp = 0;
        local.secondary_open = 0;
        for (int start = 0; start < n;) {
            if (result.path[start]) {
                ++start;
                continue;
            }
            int end = start + 1;
            while (end < n && !result.path[end])
                ++end;
            if (bases[end] - bases[start] >= local.opening) {
                auto inner =
                    choose(std::vector<Block>(blocks.begin() + start, blocks.begin() + end), local);
                int max_id = 0;
                for (int k = start; k < end; ++k) {
                    int value = inner.path[k - start];
                    result.path[k] = value > 0 ? id + value : value;
                    max_id = std::max(max_id, value);
                }
                id += max_id;
            }
            start = end;
        }
    }
    // An independent short alignment can be genuine. Apply the evidence floor
    // to an entire nearby monotone run, so an indel splitting a block cannot
    // change its status. Never count unaligned flanks toward its support.
    if (cfg.orphan_bp) {
        for (int start = 0; start < n;) {
            if (result.path[start]) {
                ++start;
                continue;
            }
            int end = start + 1;
            while (end < n && !result.path[end]) {
                const auto& a = blocks[end - 1];
                const auto& b = blocks[end];
                int tq = b.t - a.t - a.length;
                if (a.target != b.target || a.reverse != b.reverse || tq < 0 || tq > 10000 ||
                    b.q - a.q - a.length > 10000)
                    break;
                ++end;
            }
            std::int64_t supported = 0, reciprocal = 0;
            for (int i = start; i < end; ++i) {
                if (blocks[i].support >= 1)
                    supported += blocks[i].length;
                if (blocks[i].support == 2)
                    reciprocal += blocks[i].length;
            }
            const auto bp = bases[end] - bases[start];
            // Rescue short fragments with an independently corroborated locus.
            // A sequence represented at ambiguous loci needs more paired bases.
            const int weak = cfg.orphan_bp;
            const int floor = 2 * reciprocal >= bp  ? (weak + 2) / 3
                              : 2 * supported >= bp ? (2 * weak + 1) / 3
                                                    : weak;
            if (bp < floor)
                std::fill(result.path.begin() + start, result.path.begin() + end, -2);
            start = end;
        }
    }
    return result;
}
}  // namespace continuity
