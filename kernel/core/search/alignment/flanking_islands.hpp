#pragma once
namespace domain_refine {
// Align the interval between two conserved peptide islands. The shorter gap
// model is linear for this small, bounded bridge, with both endpoints fixed.
inline std::vector<std::pair<int, int>> island_bridge(std::string_view q, std::string_view t) {
    int m = q.size(), n = t.size(), w = n + 1;
    std::vector<int> dp((m + 1) * w);
    for (int j = 0; j <= n; ++j)
        dp[j] = -4 * j;
    for (int i = 1; i <= m; ++i) {
        dp[i * w] = -4 * i;
        for (int j = 1; j <= n; ++j)
            dp[i * w + j] =
                std::max({dp[(i - 1) * w + j - 1] + protein_splice::score_aa(q[i - 1], t[j - 1]),
                          dp[(i - 1) * w + j] - 4, dp[i * w + j - 1] - 4});
    }
    std::vector<std::pair<int, int>> out;
    while (m && n) {
        int v = dp[m * w + n];
        if (v == dp[(m - 1) * w + n - 1] + protein_splice::score_aa(q[m - 1], t[n - 1]))
            out.emplace_back(--m, --n);
        else if (v == dp[(m - 1) * w + n] - 4)
            --m;
        else
            --n;
    }
    return out;
}

inline int flanking_island(const Orf& a, const Orf& b, int x, int y, int dir, Ledger& map,
                           int& budget) {
    auto unassigned = [&](const Orf& o, int start, const auto& axis) {
        std::string tail;
        for (int k = 1; k <= 160; ++k) {
            int i = start + dir * k;
            if (i < 0 || i >= int(o.peptide.size()))
                break;
            if (axis[physical(o.start + 3 * i + 1, axis.size(), o.reverse)] >= 0)
                break;
            tail += o.peptide[i];
        }
        return tail;
    };
    auto q = unassigned(a, x, map.to);
    if (q.size() < 12)
        return 0;
    auto t = unassigned(b, y, map.from);
    int cells = int(q.size() * t.size());
    if (t.size() < 12 || 3 * cells > budget)
        return 0;
    budget -= 3 * cells;
    auto island = local(q, t, 9, 1, 1);
    if (island.score < 28 || island.codons.size() < 10)
        return 0;
    std::string reversed(t.rbegin(), t.rend());
    if (island.score < local(q, reversed, 9, 1, 1).score + 10)
        return 0;
    auto point = [&](int i, int j, int k) {
        return Point{physical(a.start + 3 * (x + dir * (i + 1)) + k, map.q.size(), a.reverse),
                     physical(b.start + 3 * (y + dir * (j + 1)) + k, map.t.size(), b.reverse),
                     a.reverse != b.reverse};
    };
    unsigned exact = 0;
    int synonymous = 0;
    for (auto [i, j] : island.codons) {
        if (q[i] != t[j])
            continue;
        exact |= 1u << (q[i] - 'A');
        bool changed = false;
        for (int k = 0; k < 3; ++k)
            changed |= !map.same(point(i, j, k));
        synonymous += changed;
    }
    if (__builtin_popcount(exact) < 4 || synonymous < 2)
        return 0;
    auto [lo, lt] = island.codons.front();
    auto pairs = island.codons;
    if (std::max(lo, lt) <= 80 && std::max(lo, lt) <= 3 * (std::min(lo, lt) + 3)) {
        auto bridge =
            island_bridge(std::string_view(q).substr(0, lo), std::string_view(t).substr(0, lt));
        pairs.insert(pairs.end(), bridge.begin(), bridge.end());
    }
    std::vector<Point> add;
    for (auto [i, j] : pairs)
        for (int k = 0; k < 3; ++k) {
            auto p = point(i, j, k);
            if (map.to[p.q] >= 0 || map.from[p.t] >= 0)
                continue;
            add.push_back(p);
        }
    return map.add(add);
}
}  // namespace domain_refine
