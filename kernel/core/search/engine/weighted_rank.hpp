#pragma once
#include <numeric>
namespace lia_weighted_order {
inline void weighted_dp(const i64* q, const i64* t, const i64* weights, i64 n, int direction,
                        bool reverse, i64* scores, i64* parents) {
    require(n >= 0 && (direction == 1 || direction == -1), "DP arguments");
    int transform = direction * (reverse ? -1 : 1);
    std::vector<i64> order(size_t(n), 0), axes(size_t(n), 0);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](i64 a, i64 b) {
        return q[a] != q[b] ? (reverse ? q[a] > q[b] : q[a] < q[b]) : a < b;
    });
    for (i64 i = 0; i < n; ++i) {
        require(t[i] != std::numeric_limits<i64>::min(), "DP coordinate overflow");
        axes[i] = transform * t[i];
    }
    std::sort(axes.begin(), axes.end());
    axes.erase(std::unique(axes.begin(), axes.end()), axes.end());
    using Item = std::pair<i64, i64>;
    std::vector<Item> tree(axes.size() + 1, {-1, -1});
    auto better = [](Item a, Item b) {
        return a.first > b.first || (a.first == b.first && a.second < b.second);
    };
    std::vector<std::pair<size_t, i64>> pending;
    for (i64 start = 0; start < n;) {
        i64 end = start + 1;
        while (end < n && q[order[end]] == q[order[start]])
            ++end;
        pending.clear();
        for (i64 z = start; z < end; ++z) {
            i64 i = order[z];
            size_t p = std::lower_bound(axes.begin(), axes.end(), transform * t[i]) - axes.begin();
            Item best{0, -1};
            for (size_t k = p; k; k -= k & -k)
                if (better(tree[k], best))
                    best = tree[k];
            require(weights[i] > 0 && best.first <= std::numeric_limits<i64>::max() - weights[i],
                    "weighted rank score range");
            scores[i] = best.first + weights[i];
            parents[i] = best.second;
            pending.push_back({p + 1, i});
        }
        for (auto [p, i] : pending)
            for (; p < tree.size(); p += p & -p)
                if (better({scores[i], i}, tree[p]))
                    tree[p] = {scores[i], i};
        start = end;
    }
}

inline RankResult* rank(const RankRun* runs, i64 nr, i64 n, const i64* weights, i64* support,
                        i64* metadata, bool need_support = true) {
    require(n >= 0 && nr >= 0, "rank sizes");
    std::vector<i64> q(size_t(n), 0), t(size_t(n), 0), sources(size_t(n), 0);
    i64 at = 0;
    for (i64 r = 0; r < nr; ++r) {
        const auto& p = runs[r];
        require(p.qs >= 0 && p.qe >= p.qs && p.ts >= 0 && p.te >= p.ts, "rank run coordinates");
        require(p.qe - p.qs == p.te - p.ts, "rank run consumes both axes equally");
        for (i64 i = 0; i < p.qe - p.qs; ++i) {
            require(at < n, "rank count mismatch");
            q[at] = p.qs + i;
            t[at] = p.strand == 1 ? p.ts + i : p.te - 1 - i;
            sources[at] = r;
            ++at;
        }
    }
    require(at == n && n > 0, "rank count mismatch");
    // Keep the original four-pass implementation available for exact ablation.
    std::unique_ptr<RankLayout> layout;
    if (!std::getenv("LIA_NO_WEIGHTED_LAYOUT"))
        layout = std::make_unique<RankLayout>(q.data(), t.data(), n);
    std::vector<i64> forward(size_t(n), 0), backward(need_support ? size_t(n) : 0, 0),
        parents(size_t(n), 0), through(need_support ? size_t(n) : 0, 0), chosen;
    i64 best = -1, selected_direction = 1;
    for (int d : {1, -1}) {
        if (layout)
            layout->run(d, false, forward.data(), parents.data(), weights);
        else
            weighted_dp(q.data(), t.data(), weights, n, d, false, forward.data(), parents.data());
        i64 last = 0;
        for (i64 i = 1; i < n; ++i)
            if (forward[i] > forward[last])
                last = i;
        metadata[d == 1 ? 1 : 2] = forward[last];
        if (forward[last] > best) {
            best = forward[last];
            selected_direction = d;
            chosen.clear();
            for (i64 i = last; i >= 0; i = parents[i])
                chosen.push_back(i);
        }
        if (need_support) {
            if (layout)
                layout->run(d, true, backward.data(), parents.data(), weights);
            else
                weighted_dp(q.data(), t.data(), weights, n, d, true, backward.data(),
                            parents.data());
            for (i64 i = 0; i < n; ++i)
                through[i] = std::max(through[i], forward[i] - weights[i] + backward[i]);
        }
    }
    // A representative-only caller consumes no all-optimal support.
    if (need_support) {
        std::vector<uint8_t> in_chosen(size_t(n), 0);
        for (i64 i : chosen)
            in_chosen[i] = 1;
        for (i64 r = 0; r < nr; ++r) {
            support[4 * r] = support[4 * r + 1] = support[4 * r + 3] = 0;
            support[4 * r + 2] = best;
        }
        for (i64 i = 0; i < n; ++i) {
            i64 *s = support + 4 * sources[i], loss = best - through[i];
            s[0] += in_chosen[i];
            s[1] += loss == 0;
            s[2] = std::min(s[2], loss);
            s[3] = std::max(s[3], loss);
        }
    }
    std::sort(chosen.begin(), chosen.end(), [&](i64 a, i64 b) {
        if (q[a] != q[b])
            return q[a] < q[b];
        if (t[a] != t[b])
            return t[a] < t[b];
        return sources[a] < sources[b];
    });
    auto result = new RankResult();
    try {
        i64 exceptions = 0;
        for (i64 i : chosen) {
            i64 x = q[i], y = t[i], s = runs[sources[i]].strand;
            exceptions += s != selected_direction;
            if (!result->paths.empty()) {
                auto& p = result->paths.back();
                if (p.qe == x && p.strand == s && (s == 1 ? p.te == y : p.ts == y + 1)) {
                    p.qe = x + 1;
                    p.ts = std::min(p.ts, y);
                    p.te = std::max(p.te, y + 1);
                    continue;
                }
            }
            result->paths.push_back({x, x + 1, y, y + 1, s});
        }
        metadata[0] = best;
        metadata[3] = selected_direction;
        metadata[4] = exceptions;
    } catch (...) {
        delete result;
        throw;
    }
    return result;
}
}  // namespace lia_weighted_order
