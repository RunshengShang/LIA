#pragma once
// Included in domain_refine, after gap_partners and reliable_flank.
inline int seeded_edge(Ledger& map, int origin, int dx, int extent_q, int extent_t,
                       long long& remaining) {
    if (!reliable_flank(map, origin, -dx))
        return 0;
    bool rev = map.rev[origin];
    int y = map.to[origin], dy = dx * (rev ? -1 : 1);
    std::string a, b;
    for (int i = 1; i <= std::min(extent_q, 72); ++i) {
        int x = origin + dx * i;
        if (map.to[x] >= 0 || competitive::base(map.q[x]) < 0)
            break;
        a += map.q[x];
    }
    for (int j = 1; j <= std::min(extent_t, 72); ++j) {
        int v = y + dy * j;
        if (map.from[v] >= 0 || competitive::base(map.t[v]) < 0)
            break;
        b += rev ? competitive::complement(map.t[v]) : map.t[v];
    }
    constexpr int k = 8;
    if (a.size() < k || b.size() < k)
        return 0;
    std::string_view av(a), bv(b);
    for (int i = int(a.size()) - k; i >= 0; --i) {
        auto word = av.substr(i, k);
        unsigned mask = 0;
        for (char ch : word)
            mask |= 1u << competitive::base(ch);
        if (__builtin_popcount(mask) < 3)
            continue;
        auto hit = bv.find(word);
        if (hit == bv.npos || std::abs(i - int(hit)) > 10 || bv.find(word, hit + 1) != bv.npos ||
            av.find(word) != std::size_t(i) || av.find(word, i + 1) != av.npos)
            continue;
        auto l = av.substr(0, i + k), r = bv.substr(0, hit + k);
        long long cost = 2LL * l.size() * r.size();
        if (cost > remaining)
            return 0;
        remaining -= cost;
        auto p = gap_partners(l, r, 5, false), q = gap_partners(l, r, 9, true);
        int ident = 0;
        std::vector<Point> novel;
        for (int u = 0; u < int(l.size()); ++u)
            if (p[u] >= 0 && p[u] == q[u]) {
                ident += l[u] == r[p[u]];
                novel.push_back({origin + dx * (1 + u), y + dy * (1 + p[u]), rev});
            }
        if (4 * ident < 3 * int(std::max(l.size(), r.size())))
            return 0;
        return map.add(novel);
    }
    return 0;
}
