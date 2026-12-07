#pragma once

#include "gap_axis.hpp"
#include "local_rank.hpp"
#include "parallel_chain.hpp"

namespace rawsynteny {

struct ChainMembership {
    std::int64_t score = 0;
    bool primary = false;
};

inline std::int64_t limit_chain_inheritance(const ChainMembership& membership,
                                            std::int64_t weighted_score, int witness,
                                            std::int64_t inherited) {
    if (membership.primary)
        return inherited;
    auto supported = (membership.score - weighted_score) / 4;
    if (witness == 2)
        supported = std::max(supported, local_evidence::inherited(inherited));
    return std::min(inherited, supported);
}

namespace membership_detail {

struct Trace {
    std::vector<chain_detail::Box> boxes;
    std::vector<int> canonical_order;
    std::vector<std::int64_t> scores;
    std::vector<int> previous;
};

inline std::int64_t link_cost(const chain_detail::Box& prior, const chain_detail::Box& current) {
    return 100LL + (current.query_start - prior.query_end) +
           (current.target_start - prior.target_end);
}

inline Trace trace(const std::vector<projection::Block>& rows, const std::vector<int>& strand,
                   int target_length) {
    Trace result;
    result.boxes.reserve(strand.size());
    std::vector<int> target_ends;
    target_ends.reserve(strand.size());
    for (int id : strand) {
        const auto& b = rows[id];
        const int target_start = b.rev ? target_length - b.u : b.t;
        const int target_end = b.rev ? target_length - b.t : b.u;
        result.boxes.push_back({b.q, b.e, target_start, target_end});
        target_ends.push_back(target_end);
    }
    auto stable_key = [&](int index) {
        const auto& b = rows[strand[index]];
        const auto& box = result.boxes[index];
        return std::tuple{
            box.query_start, box.query_end, box.target_start, box.target_end, -b.score,
            -b.paired,       b.off};
    };
    auto& starts = result.canonical_order;
    starts.resize(strand.size());
    std::iota(starts.begin(), starts.end(), 0);
    std::sort(starts.begin(), starts.end(),
              [&](int a, int b) { return stable_key(a) < stable_key(b); });
    std::vector<int> priority(strand.size());
    for (std::size_t i = 0; i < starts.size(); ++i)
        priority[starts[i]] = int(i);

    auto ends = starts;
    std::sort(ends.begin(), ends.end(), [&](int a, int b) {
        return std::pair{result.boxes[a].query_end, priority[a]} <
               std::pair{result.boxes[b].query_end, priority[b]};
    });
    std::sort(target_ends.begin(), target_ends.end());
    target_ends.erase(std::unique(target_ends.begin(), target_ends.end()), target_ends.end());

    struct Entry {
        std::int64_t value = INT64_MIN / 4;
        int row = -1;
    };
    auto best_of = [&](Entry a, Entry b) {
        if (a.value != b.value)
            return a.value > b.value ? a : b;
        if (a.row == -1)
            return b;
        if (b.row == -1)
            return a;
        return priority[a.row] < priority[b.row] ? a : b;
    };
    std::vector<Entry> tree(target_ends.size() + 1);
    result.scores.resize(strand.size());
    result.previous.resize(strand.size(), -1);
    std::size_t cursor = 0;
    for (int index : starts) {
        const auto& current = result.boxes[index];
        while (cursor < ends.size() &&
               result.boxes[ends[cursor]].query_end <= current.query_start) {
            const int prior = ends[cursor++];
            const auto& observed = result.boxes[prior];
            const Entry prediction{result.scores[prior] + observed.query_end + observed.target_end,
                                   prior};
            const auto end =
                std::lower_bound(target_ends.begin(), target_ends.end(), observed.target_end);
            for (auto pos = std::size_t(end - target_ends.begin()) + 1; pos < tree.size();
                 pos += pos & -pos) {
                tree[pos] = best_of(tree[pos], prediction);
            }
        }
        const auto end =
            std::upper_bound(target_ends.begin(), target_ends.end(), current.target_start);
        Entry best;
        for (auto pos = std::size_t(end - target_ends.begin()); pos; pos -= pos & -pos)
            best = best_of(best, tree[pos]);
        const std::int64_t linked_score =
            best.value - current.query_start - current.target_start - 100;
        result.scores[index] = rows[strand[index]].score + std::max<std::int64_t>(0, linked_score);
        if (linked_score > 0)
            result.previous[index] = best.row;
    }
    return result;
}

inline std::vector<ChainMembership> disjoint_segments(const std::vector<projection::Block>& rows,
                                                      const std::vector<int>& strand,
                                                      Trace& trace) {
    auto& endpoints = trace.canonical_order;
    std::stable_sort(endpoints.begin(), endpoints.end(),
                     [&](int a, int b) { return trace.scores[a] > trace.scores[b]; });
    std::vector<ChainMembership> membership(strand.size());
    std::vector<unsigned char> assigned(strand.size());
    std::vector<int> segment;
    bool primary = true;
    for (int endpoint : endpoints) {
        if (assigned[endpoint])
            continue;
        segment.clear();
        for (int row = endpoint; row >= 0 && !assigned[row]; row = trace.previous[row]) {
            assigned[row] = true;
            segment.push_back(row);
        }

        // Traceback is in reverse order. Recompute from the first unclaimed
        // row, excluding both the shared prefix and the link into this segment.
        std::int64_t score = rows[strand[segment.back()]].score;
        for (std::size_t i = segment.size() - 1; i > 0; --i) {
            const int prior = segment[i], next = segment[i - 1];
            score += rows[strand[next]].score - link_cost(trace.boxes[prior], trace.boxes[next]);
        }
        for (int row : segment)
            membership[row] = {std::max(score, rows[strand[row]].score), primary};
        primary = false;
    }
    return membership;
}

}  // namespace membership_detail

template <class Run>
std::vector<ChainMembership> rank_chain_members(std::vector<projection::Block>& rows,
                                                const std::vector<int> (&strand)[2],
                                                int query_length, int target_length, Run run) {
    std::array<std::vector<std::int64_t>, 2> forward;
    std::array<std::vector<ChainMembership>, 2> membership;
    std::array<std::vector<std::int64_t>, 2> backward;
    run(4, [&](std::size_t job) {
        const auto sign = job / 2;
        if (strand[sign].empty())
            return;
        if (job % 2) {
            backward[sign] =
                chain_detail::direction(rows, strand[sign], query_length, target_length, true);
        } else {
            auto trace = membership_detail::trace(rows, strand[sign], target_length);
            membership[sign] = membership_detail::disjoint_segments(rows, strand[sign], trace);
            forward[sign] = std::move(trace.scores);
        }
    });
    std::vector<ChainMembership> result(rows.size());
    for (std::size_t sign = 0; sign < 2; ++sign) {
        for (std::size_t i = 0; i < strand[sign].size(); ++i) {
            const int id = strand[sign][i];
            rows[id].rank = forward[sign][i] + backward[sign][i] - rows[id].score;
            result[id] = membership[sign][i];
        }
    }
    return result;
}

}  // namespace rawsynteny
