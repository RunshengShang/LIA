#pragma once
// Immutable coordinate preparation shared by the four exact rank passes.
// Only traversal and compressed ranks are reused; scores/parents are recomputed.
struct RankLayout {
    const i64* q;
    std::vector<i64> order;
    std::vector<std::size_t> target_rank;
    std::size_t distinct = 0;
    using Item = std::pair<i64, i64>;
    std::vector<Item> tree;

    static bool dense_span(i64 lo, i64 hi, std::size_t n, std::size_t& span) {
        // Unsigned subtraction also handles signed coordinates across zero.
        const auto distance = std::uint64_t(hi) - std::uint64_t(lo);
        if (distance >= 4000000 || distance >= std::uint64_t(n) * 2 + 1024)
            return false;
        span = std::size_t(distance) + 1;
        return true;
    }
    RankLayout(const i64* query, const i64* target, i64 count) : q(query) {
        require(count >= 0, "DP arguments");
        const auto n = std::size_t(count);
        order.resize(n);
        target_rank.resize(n);
        if (!n) {
            tree.assign(1, {-1, -1});
            return;
        }
        auto qrange = std::minmax_element(q, q + n),
             trange = std::minmax_element(target, target + n);
        require(*trange.first != std::numeric_limits<i64>::min(), "DP coordinate overflow");
        std::size_t span = 0;
        if (dense_span(*qrange.first, *qrange.second, n, span)) {
            const auto lo = *qrange.first;
            std::vector<std::size_t> offsets(span, 0);
            for (std::size_t i = 0; i < n; ++i)
                ++offsets[std::size_t(std::uint64_t(q[i]) - std::uint64_t(lo))];
            std::size_t next = 0;
            for (auto& x : offsets) {
                auto amount = x;
                x = next;
                next += amount;
            }
            // Original index order resolves every equal-coordinate tie.
            for (std::size_t i = 0; i < n; ++i)
                order[offsets[std::size_t(std::uint64_t(q[i]) - std::uint64_t(lo))]++] = i;
        } else {
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(),
                      [&](i64 a, i64 b) { return q[a] != q[b] ? q[a] < q[b] : a < b; });
        }
        if (dense_span(*trange.first, *trange.second, n, span)) {
            const auto lo = *trange.first;
            std::vector<std::size_t> ranks(span, 0);
            for (std::size_t i = 0; i < n; ++i)
                ranks[std::size_t(std::uint64_t(target[i]) - std::uint64_t(lo))] = 1;
            for (auto& x : ranks)
                if (x)
                    x = distinct++;
            for (std::size_t i = 0; i < n; ++i)
                target_rank[i] = ranks[std::size_t(std::uint64_t(target[i]) - std::uint64_t(lo))];
        } else {
            std::vector<i64> axes(target, target + n);
            std::sort(axes.begin(), axes.end());
            axes.erase(std::unique(axes.begin(), axes.end()), axes.end());
            distinct = axes.size();
            for (std::size_t i = 0; i < n; ++i)
                target_rank[i] =
                    std::lower_bound(axes.begin(), axes.end(), target[i]) - axes.begin();
        }
        tree.resize(distinct + 1);
    }
    void run(int direction, bool reverse, i64* scores, i64* parents, const i64* weights = nullptr) {
        require(direction == 1 || direction == -1, "DP arguments");
        std::fill(tree.begin(), tree.end(), Item{-1, -1});
        const bool flipped = direction * (reverse ? -1 : 1) < 0;
        auto rank = [&](i64 i) { return flipped ? distinct - 1 - target_rank[i] : target_rank[i]; };
        auto better = [](Item a, Item b) {
            return a.first > b.first || (a.first == b.first && a.second < b.second);
        };
        auto group = [&](std::size_t begin, std::size_t end) {
            // Delay all updates until this query-coordinate group is scored.
            for (auto z = begin; z < end; ++z) {
                const auto i = order[z];
                Item best{0, -1};
                for (auto k = rank(i); k; k -= k & -k)
                    if (better(tree[k], best))
                        best = tree[k];
                const i64 weight = weights ? weights[i] : 1;
                require(weight > 0 && best.first <= std::numeric_limits<i64>::max() - weight,
                        "weighted rank score range");
                scores[i] = best.first + weight;
                parents[i] = best.second;
            }
            for (auto z = begin; z < end; ++z) {
                const auto i = order[z];
                const Item value{scores[i], i};
                for (auto k = rank(i) + 1; k < tree.size(); k += k & -k)
                    if (better(value, tree[k]))
                        tree[k] = value;
            }
        };
        if (!reverse) {
            for (std::size_t begin = 0; begin < order.size();) {
                auto end = begin + 1;
                while (end < order.size() && q[order[end]] == q[order[begin]])
                    ++end;
                group(begin, end);
                begin = end;
            }
        } else {
            for (auto end = order.size(); end;) {
                auto begin = end - 1;
                while (begin && q[order[begin - 1]] == q[order[end - 1]])
                    --begin;
                group(begin, end);
                end = begin;
            }
        }
    }
};
