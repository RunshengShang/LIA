#pragma once
namespace domain_refine {
// Resolve a bounded indel using two scoring schemes and opposing tie orders.
// Only coordinates agreed on by both traces may enter the primary matching.
inline std::vector<int> gap_partners(std::string_view a, std::string_view b, int gap_open,
                                     bool prefer_gap) {
    const int m = int(a.size()), n = int(b.size()), w = n + 1, neg = -1000000;
    std::vector<int> prev(w, neg), curr(w, neg), vertical(w, neg), partner(m, -1);
    std::vector<unsigned char> parents((m + 1) * w);
    prev[0] = 0;
    for (int j = 1; j <= n; ++j)
        prev[j] = -gap_open - j + 1;
    for (int i = 1; i <= m; ++i) {
        curr[0] = -gap_open - i + 1;
        int horizontal = neg;
        for (int j = 1; j <= n; ++j) {
            int sub = a[i - 1] == b[j - 1] ? 3 : -3;
            int diag = prev[j - 1] + sub;
            bool ext_v = vertical[j] - 1 >= prev[j] - gap_open;
            bool ext_h = horizontal - 1 >= curr[j - 1] - gap_open;
            vertical[j] = std::max(vertical[j] - 1, prev[j] - gap_open);
            horizontal = std::max(horizontal - 1, curr[j - 1] - gap_open);
            int best = std::max({diag, vertical[j], horizontal});
            curr[j] = best;
            int state = prefer_gap ? (best == horizontal    ? 3
                                      : best == vertical[j] ? 2
                                                            : 1)
                                   : (best == diag          ? 1
                                      : best == vertical[j] ? 2
                                                            : 3);
            parents[i * w + j] = state | (ext_v ? 4 : 0) | (ext_h ? 8 : 0);
        }
        prev.swap(curr);
    }
    int i = m, j = n, state = 0;
    while (i > 0 && j > 0) {
        const int trace = parents[i * w + j];
        if (!state)
            state = trace & 3;
        if (state == 1) {
            partner[--i] = --j;
            state = 0;
        } else if (state == 2) {
            --i;
            state = (trace & 4) ? 2 : 0;
        } else {
            --j;
            state = (trace & 8) ? 3 : 0;
        }
    }
    return partner;
}
inline bool reliable_flank(const Ledger& map, int x, int inward) {
    bool rev = map.rev[x];
    int y = map.to[x], matches = 0;
    unsigned letters = 0;
    for (int k = 0; k < 12; ++k) {
        int u = x + k * inward, v = y + k * inward * (rev ? -1 : 1);
        if (u < 0 || u >= int(map.q.size()) || v < 0 || v >= int(map.t.size()) ||
            !map.agrees({u, v, rev}))
            return false;
        int base = competitive::base(map.q[u]);
        if (base >= 0 && map.same({u, v, rev})) {
            ++matches;
            letters |= 1u << base;
        }
    }
    return matches >= 9 && __builtin_popcount(letters) >= 3;
}
#include <alignment/edge_seed_extension.hpp>
inline int supported_holes(Ledger& map) {
    int left = -1, gain = 0;
    long long remaining = 2000000;
    for (int right = 0; right < int(map.to.size()); ++right) {
        if (map.to[right] < 0)
            continue;
        int x = left;
        left = right;
        if (x < 0 || right == x + 1 || map.rev[x] != map.rev[right])
            continue;
        bool rev = map.rev[x];
        int dy = rev ? -1 : 1;
        int m = right - x - 1, n = (map.to[right] - map.to[x]) * dy - 1;
        if (n < 1)
            continue;
        if (std::max(m, n) > 192 || std::max(m, n) > 2 * std::min(m, n) + 12) {
            if (std::min(m, n) >= 8 && std::max(m, n) <= 64000) {
                gain += seeded_edge(map, x, 1, m, n, remaining);
                gain += seeded_edge(map, right, -1, m, n, remaining);
            }
            continue;
        }
        if (!reliable_flank(map, x, -1) || !reliable_flank(map, right, 1))
            continue;
        int y = map.to[x];
        std::string a = map.q.substr(x + 1, m), b;
        b.reserve(n);
        for (int k = 1; k <= n; ++k) {
            int v = y + dy * k;
            if (map.from[v] >= 0)
                break;
            b += rev ? competitive::complement(map.t[v]) : map.t[v];
        }
        if (int(b.size()) != n || a.find_first_not_of("ACGT") != std::string::npos ||
            b.find_first_not_of("ACGT") != std::string::npos)
            continue;
        std::vector<Point> novel;
        if (a == b) {
            for (int i = 0; i < m; ++i)
                novel.push_back({x + 1 + i, y + dy * (i + 1), rev});
        } else {
            // An exact word in the free interior warrants the quadratic work.
            // Very short gaps use the two pre-existing 12-base flanks.
            if (std::max(m, n) > 10) {
                bool witness = false;
                for (int k = 0; k + 5 <= m && !witness; ++k) {
                    auto word = std::string_view(a).substr(k, 5);
                    unsigned letters = 0;
                    for (char ch : word)
                        letters |= 1u << competitive::base(ch);
                    witness = __builtin_popcount(letters) >= 3 &&
                              std::string_view(b).find(word) != std::string_view::npos;
                }
                if (!witness)
                    continue;
            }
            if (2LL * m * n > remaining)
                continue;
            remaining -= 2LL * m * n;
            auto p = gap_partners(a, b, 5, false), q = gap_partners(a, b, 9, true);
            int matches = 0;
            for (int i = 0; i < m; ++i)
                if (p[i] >= 0 && p[i] == q[i]) {
                    matches += a[i] == b[p[i]];
                    novel.push_back({x + 1 + i, y + dy * (1 + p[i]), rev});
                }
            if (novel.empty() || 2 * matches < int(novel.size()) ||
                2 * int(novel.size()) < std::min(m, n))
                continue;
        }
        gain += map.add(novel);
    }
    return gain;
}
}  // namespace domain_refine
