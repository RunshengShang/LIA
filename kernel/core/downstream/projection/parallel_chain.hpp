#pragma once

#include "chains.hpp"

namespace rawsynteny {
namespace chain_detail {

constexpr std::size_t parallel_minimum_rows = 4096;

struct Box {
    int query_start, query_end;
    int target_start, target_end;
};

inline std::vector<std::int64_t> direction(const std::vector<projection::Block>& rows,
                                           const std::vector<int>& strand, int qlen, int tlen,
                                           bool backward) {
    const auto count = strand.size();
    std::vector<Box> boxes;
    std::vector<int> target_ends;
    boxes.reserve(count);
    target_ends.reserve(count);
    for (int id : strand) {
        const auto& block = rows[id];
        const int start = block.rev ? tlen - block.u : block.t;
        const int end = block.rev ? tlen - block.t : block.u;
        boxes.push_back(backward ? Box{qlen - block.e, qlen - block.q, tlen - end, tlen - start}
                                 : Box{block.q, block.e, start, end});
        target_ends.push_back(boxes.back().target_end);
    }
    std::vector<int> starts(count);
    std::iota(starts.begin(), starts.end(), 0);
    auto ends = starts;
    std::sort(starts.begin(), starts.end(),
              [&](int a, int b) { return boxes[a].query_start < boxes[b].query_start; });
    std::sort(ends.begin(), ends.end(),
              [&](int a, int b) { return boxes[a].query_end < boxes[b].query_end; });
    std::sort(target_ends.begin(), target_ends.end());
    target_ends.erase(std::unique(target_ends.begin(), target_ends.end()), target_ends.end());

    constexpr std::int64_t missing = INT64_MIN / 4;
    std::vector<std::int64_t> tree(target_ends.size() + 1, missing), scores(count);
    std::size_t cursor = 0;
    for (int index : starts) {
        const auto& box = boxes[index];
        // Only rows already evaluated along this direction can enter the tree.
        while (cursor < ends.size() && boxes[ends[cursor]].query_end <= box.query_start) {
            const int prior = ends[cursor++];
            const auto& previous = boxes[prior];
            const auto score = scores[prior] + previous.query_end + previous.target_end;
            const auto entry =
                std::lower_bound(target_ends.begin(), target_ends.end(), previous.target_end);
            for (std::size_t pos = std::size_t(entry - target_ends.begin()) + 1; pos < tree.size();
                 pos += pos & -pos) {
                tree[pos] = std::max(tree[pos], score);
            }
        }
        const auto entry =
            std::upper_bound(target_ends.begin(), target_ends.end(), box.target_start);
        auto best = missing;
        for (std::size_t pos = std::size_t(entry - target_ends.begin()); pos; pos -= pos & -pos) {
            best = std::max(best, tree[pos]);
        }
        scores[index] = rows[strand[index]].score +
                        std::max<std::int64_t>(0, best - box.query_start - box.target_start - 100);
    }
    return scores;
}

}  // namespace chain_detail

// run joins all directional tasks before returning. The shared runner owns the
// thread budget across chromosome pairs and independent directions.
template <class Run>
void pair_chain(std::vector<projection::Block>& rows, const std::vector<int> (&strand)[2], int qlen,
                int tlen, int lanes, Run run) {
    if (lanes <= 1 || strand[0].size() + strand[1].size() < chain_detail::parallel_minimum_rows) {
        for (const auto& ids : strand)
            projection::chain(rows, ids, qlen, tlen);
        return;
    }
    std::array<std::array<std::vector<std::int64_t>, 2>, 2> scores;
    std::array<std::pair<int, int>, 4> jobs;
    std::size_t count = 0;
    for (int sign : {0, 1}) {
        if (strand[sign].empty())
            continue;
        for (int backward : {0, 1})
            jobs[count++] = {sign, backward};
    }
    run(count, [&](std::size_t index) {
        const auto [sign, backward] = jobs[index];
        scores[sign][backward] =
            chain_detail::direction(rows, strand[sign], qlen, tlen, bool(backward));
    });
    for (int sign : {0, 1}) {
        for (std::size_t i = 0; i < strand[sign].size(); ++i) {
            auto& block = rows[strand[sign][i]];
            block.rank = scores[sign][0][i] + scores[sign][1][i] - block.score;
        }
    }
}

}  // namespace rawsynteny

namespace rawsynteny {
namespace chain_detail {
inline std::vector<std::int64_t> weighted_direction(const std::vector<projection::Block>& rows,
                                                    const std::vector<int>& strand, int qlen,
                                                    int tlen, bool backward, const GapAxis& qcost,
                                                    const GapAxis& tcost) {
    const bool flipped = backward != rows[strand.front()].rev;
    auto qvalue = [&](int x) { return backward ? -qcost(qlen - x) : qcost(x); };
    auto tvalue = [&](int x) { return flipped ? -tcost(tlen - x) : tcost(x); };
    const auto count = strand.size();
    std::vector<Box> boxes;
    std::vector<int> target_ends;
    boxes.reserve(count);
    target_ends.reserve(count);
    for (int id : strand) {
        const auto& block = rows[id];
        const int start = block.rev ? tlen - block.u : block.t;
        const int end = block.rev ? tlen - block.t : block.u;
        boxes.push_back(backward ? Box{qlen - block.e, qlen - block.q, tlen - end, tlen - start}
                                 : Box{block.q, block.e, start, end});
        target_ends.push_back(boxes.back().target_end);
    }
    std::vector<int> starts(count);
    std::iota(starts.begin(), starts.end(), 0);
    auto ends = starts;
    std::sort(starts.begin(), starts.end(),
              [&](int a, int b) { return boxes[a].query_start < boxes[b].query_start; });
    std::sort(ends.begin(), ends.end(),
              [&](int a, int b) { return boxes[a].query_end < boxes[b].query_end; });
    std::sort(target_ends.begin(), target_ends.end());
    target_ends.erase(std::unique(target_ends.begin(), target_ends.end()), target_ends.end());

    constexpr std::int64_t missing = INT64_MIN / 4;
    std::vector<std::int64_t> tree(target_ends.size() + 1, missing), scores(count);
    std::size_t cursor = 0;
    for (int index : starts) {
        const auto& box = boxes[index];
        // Only rows already evaluated along this direction can enter the tree.
        while (cursor < ends.size() && boxes[ends[cursor]].query_end <= box.query_start) {
            const int prior = ends[cursor++];
            const auto& previous = boxes[prior];
            const auto score =
                scores[prior] + qvalue(previous.query_end) + tvalue(previous.target_end);
            const auto entry =
                std::lower_bound(target_ends.begin(), target_ends.end(), previous.target_end);
            for (std::size_t pos = std::size_t(entry - target_ends.begin()) + 1; pos < tree.size();
                 pos += pos & -pos) {
                tree[pos] = std::max(tree[pos], score);
            }
        }
        const auto entry =
            std::upper_bound(target_ends.begin(), target_ends.end(), box.target_start);
        auto best = missing;
        for (std::size_t pos = std::size_t(entry - target_ends.begin()); pos; pos -= pos & -pos) {
            best = std::max(best, tree[pos]);
        }
        scores[index] = 4 * rows[strand[index]].score +
                        std::max<std::int64_t>(0, best - qvalue(box.query_start) -
                                                      tvalue(box.target_start) - 400);
    }
    return scores;
}

}  // namespace chain_detail
template <class Run>
void weighted_chain(std::vector<projection::Block>& rows, const std::vector<int> (&strand)[2],
                    int qlen, int tlen, const GapAxis& qcost, const GapAxis& tcost, Run run) {
    std::array<std::array<std::vector<std::int64_t>, 2>, 2> scores;
    std::array<std::pair<int, int>, 4> jobs;
    std::size_t count = 0;
    for (int sign : {0, 1}) {
        if (strand[sign].empty())
            continue;
        for (int backward : {0, 1})
            jobs[count++] = {sign, backward};
    }
    run(count, [&](std::size_t index) {
        const auto [sign, backward] = jobs[index];
        scores[sign][backward] = chain_detail::weighted_direction(rows, strand[sign], qlen, tlen,
                                                                  bool(backward), qcost, tcost);
    });
    for (int sign : {0, 1}) {
        for (std::size_t i = 0; i < strand[sign].size(); ++i) {
            auto& block = rows[strand[sign][i]];
            block.rank =
                (scores[sign][0][i] + scores[sign][1][i] - 8 * block.score) / 4 + block.score;
        }
    }
}

}  // namespace rawsynteny
