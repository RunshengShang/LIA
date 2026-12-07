#pragma once

#include "input.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <vector>

namespace flank_windows_detail {
constexpr int LOCAL_GAP_BP = 2000;
constexpr int LOCAL_SUPPORT_BP = 128;

template <class Anchor> bool same_chain(const Anchor& left, const Anchor& right) {
    return left.partner == right.partner && left.rev == right.rev && left.t + left.n <= right.t;
}

template <class Anchor> bool local_neighbors(const Anchor& left, const Anchor& right) {
    return same_chain(left, right) && right.q - (left.q + left.n) <= LOCAL_GAP_BP &&
           right.t - (left.t + left.n) <= LOCAL_GAP_BP;
}

template <class Anchor> std::vector<bool> local_support(const std::vector<Anchor>& rows) {
    std::vector<bool> supported(rows.size(), false);
    for (std::size_t first = 0; first < rows.size();) {
        std::size_t end = first + 1;
        int paired = std::min(rows[first].n, LOCAL_SUPPORT_BP);
        while (end < rows.size() && local_neighbors(rows[end - 1], rows[end])) {
            paired += std::min(rows[end].n, LOCAL_SUPPORT_BP - paired);
            ++end;
        }
        if (paired == LOCAL_SUPPORT_BP)
            std::fill(supported.begin() + first, supported.begin() + end, true);
        first = end;
    }
    return supported;
}

struct Window {
    int q0, q1, t0, t1;

    bool nonempty() const {
        return q0 < q1 && t0 < t1;
    }
};

template <class Anchor> Window upstream(const Anchor& right, int query_limit, int limit) {
    const int q0 = right.q - std::min(limit, right.q - query_limit);
    return {q0, right.q, right.t - std::min(limit, right.t), right.t};
}

template <class Anchor>
Window downstream(const Anchor& left, int query_limit, int target_length, int limit) {
    const int q0 = left.q + left.n;
    const int t0 = left.t + left.n;
    return {q0, q0 + std::min(limit, query_limit - q0), t0,
            t0 + std::min(limit, target_length - t0)};
}
}  // namespace flank_windows_detail

// Append windows over disjoint query intervals. Newly appended IDs in each
// group are in query order. A caller combining them with existing windows can
// sort the combined IDs by q0 after appending with include_internal=false.
// Target coordinates are always oriented, including on the reverse strand.
template <class Anchor, class Gap, class Groups>
void make_flank_windows(const std::vector<std::vector<Anchor>>& anchors,
                        const projection::Fasta& query, const projection::Fasta& target, int limit,
                        std::vector<Gap>& gaps, Groups& groups, bool include_internal = true) {
    using namespace flank_windows_detail;
    if (limit < 0 || anchors.size() != query.seq.size())
        throw std::invalid_argument("Invalid flank window input");
    if (!limit)
        return;

    for (std::size_t qi = 0; qi < anchors.size(); ++qi) {
        const auto& rows = anchors[qi];
        if (rows.empty())
            continue;
        const int query_length = query.seq[qi].length;
        int query_end = 0;
        for (const Anchor& row : rows) {
            if (row.partner < 0 || std::size_t(row.partner) >= target.seq.size() ||
                (row.rev != 0 && row.rev != 1) || row.q < query_end || row.q > query_length ||
                row.n <= 0 || row.n > query_length - row.q) {
                throw std::invalid_argument(
                    "Flank anchors are out of order, overlapping or invalid on the query");
            }
            const int t_length = target.seq[row.partner].length;
            if (row.t < 0 || row.t > t_length || row.n > t_length - row.t) {
                throw std::invalid_argument("Flank anchor coordinates exceed the oriented target");
            }
            query_end = row.q + row.n;
        }

        const auto supported = local_support(rows);
        auto emit = [&](const Anchor& anchor, Window w) {
            if (!w.nonempty())
                return;
            if (gaps.size() >= std::numeric_limits<int>::max())
                throw std::overflow_error("Too many rescue windows");
            const int id = static_cast<int>(gaps.size());
            const int query_id = static_cast<int>(qi);
            gaps.push_back({w.q0, w.q1, w.t0, w.t1, anchor.rev, query_id, anchor.partner, {}});
            groups[{query_id, anchor.partner}][anchor.rev].push_back(id);
        };

        if (supported.front())
            emit(rows.front(), upstream(rows.front(), 0, limit));
        for (std::size_t i = 1; i < rows.size(); ++i) {
            const auto& left = rows[i - 1];
            const auto& right = rows[i];
            const int left_end = left.q + left.n;
            const int right_start = right.q;
            if (left_end == right_start)
                continue;
            if (same_chain(left, right)) {
                const int target_end = left.t + left.n;
                if (include_internal && right_start - left_end <= limit &&
                    right.t - target_end <= limit) {
                    emit(left, {left_end, right_start, target_end, right.t});
                }
                // Even a very long or zero-target-gap interior is within one
                // existing chain, so it cannot start either flank.
                continue;
            }
            auto trailing = downstream(left, right_start, target.seq[left.partner].length, limit);
            auto leading = upstream(right, left_end, limit);
            const bool left_available = supported[i - 1] && trailing.nonempty();
            const bool right_available = supported[i] && leading.nonempty();
            if (left_available && right_available && trailing.q1 > leading.q0) {
                const int split = left_end + (right_start - left_end) / 2;
                trailing.q1 = split;
                leading.q0 = split;
            }
            if (left_available)
                emit(left, trailing);
            if (right_available)
                emit(right, leading);
        }
        const auto& last = rows.back();
        if (supported.back())
            emit(last, downstream(last, query_length, target.seq[last.partner].length, limit));
    }
}
