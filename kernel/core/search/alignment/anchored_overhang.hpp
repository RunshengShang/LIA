#pragma once
namespace domain_refine {
// On either side of a reliable alignment, score bounded extensions into
// unpaired DNA. Only emit pairs supported under two affine-gap costs.
struct TipPath {
    int score = 0;
    std::array<int, 65> target;
    TipPath() {
        target.fill(-1);
    }
};
inline TipPath affine_tip(std::string_view a, std::string_view b, int open, int mismatch) {
    constexpr int minus = -100000, w = 65, band = 12;
    std::array<int, w> prev, curr, vertical;
    prev.fill(minus);
    vertical.fill(minus);
    prev[0] = 0;
    std::array<unsigned char, w * w> trace{};
    for (int j = 1; j <= std::min<int>(band, b.size()); ++j)
        prev[j] = -open - j + 1;
    TipPath result;
    int end_i = 0, end_j = 0;
    for (int i = 1; i <= int(a.size()); ++i) {
        int horizontal = minus;
        curr.fill(minus);
        if (i <= band)
            curr[0] = -open - i + 1;
        int begin = std::max(1, i - band), end = std::min<int>(b.size(), i + band);
        for (int j = begin; j <= end; ++j) {
            int diag = prev[j - 1] + (a[i - 1] == b[j - 1] ? 3 : -mismatch);
            bool ev = vertical[j] - 2 > prev[j] - open, eh = horizontal - 2 > curr[j - 1] - open;
            vertical[j] = ev ? vertical[j] - 2 : prev[j] - open;
            horizontal = eh ? horizontal - 2 : curr[j - 1] - open;
            int value = std::max({diag, vertical[j], horizontal});
            curr[j] = value;
            trace[i * w + j] = (value == diag          ? 1
                                : value == vertical[j] ? 2
                                                       : 3) |
                               (ev ? 4 : 0) | (eh ? 8 : 0);
            if (value > result.score) {
                result.score = value;
                end_i = i;
                end_j = j;
            }
        }
        prev.swap(curr);
    }
    int i = end_i, j = end_j, state = 0;
    while (i && j) {
        unsigned code = trace[i * w + j];
        if (!state)
            state = code & 3;
        if (state == 1) {
            result.target[--i] = --j;
            state = 0;
        } else if (state == 2) {
            --i;
            state = (code & 4) ? 2 : 0;
        } else if (state == 3) {
            --j;
            state = (code & 8) ? 3 : 0;
        } else
            break;
    }
    return result;
}
inline int overhangs(Ledger& map) {
    int gain = 0, budget = 450000;
    const int nq = map.q.size(), nt = map.t.size();
    for (int x = 0; x < nq; ++x) {
        int y = map.to[x];
        if (y < 0)
            continue;
        for (int dir : {-1, 1}) {
            int dy = map.rev[x] ? -dir : dir;
            int u = x + dir, v = y + dy;
            if (u < 0 || u >= nq || v < 0 || v >= nt || map.to[u] >= 0 || map.from[v] >= 0)
                continue;
            if (!reliable_flank(map, x, -dir))
                continue;
            std::string a, b;
            for (; u >= 0 && u < nq && a.size() < 64 && map.to[u] < 0 &&
                   competitive::base(map.q[u]) >= 0;
                 u += dir)
                a += map.q[u];
            for (; v >= 0 && v < nt && b.size() < 64 && map.from[v] < 0 &&
                   competitive::base(map.t[v]) >= 0;
                 v += dy)
                b += map.rev[x] ? competitive::complement(map.t[v]) : map.t[v];
            if (std::min(a.size(), b.size()) < 5)
                continue;
            // Look for a short complex witness before paying for either DP.
            bool witness = false;
            for (int i = 0; i + 4 <= int(a.size()) && !witness; ++i) {
                unsigned bases = 0;
                for (int k = 0; k < 4; ++k)
                    bases |= 1u << competitive::base(a[i + k]);
                if (__builtin_popcount(bases) < 3)
                    continue;
                int lo = std::max(0, i - 12), hi = std::min<int>(b.size(), i + 16);
                if (hi > lo)
                    witness = std::string_view(b)
                                  .substr(lo, hi - lo)
                                  .find(std::string_view(a).substr(i, 4)) != std::string_view::npos;
            }
            if (!witness)
                continue;
            int cost = 2 * int(a.size()) * std::min<int>(25, b.size());
            if (cost > budget)
                continue;
            budget -= cost;
            auto first = affine_tip(a, b, 9, 3);
            if (first.score < 18)
                continue;
            auto second = affine_tip(a, b, 13, 4);
            if (second.score < 16)
                continue;
            int matches = 0;
            unsigned bases = 0;
            std::vector<Point> proposal;
            for (int k = 0; k < int(a.size()); ++k) {
                int j = first.target[k];
                if (j < 0 || j != second.target[k])
                    continue;
                if (a[k] == b[j]) {
                    ++matches;
                    bases |= 1u << competitive::base(a[k]);
                }
                proposal.push_back({x + dir * (k + 1), y + dy * (j + 1), map.rev[x]});
            }
            if (matches >= 6 && 5 * matches >= 3 * int(proposal.size()) &&
                __builtin_popcount(bases) >= 3)
                gain += map.add(proposal);
        }
        if (budget < 50)
            break;
    }
    return gain;
}
}  // namespace domain_refine
