#pragma once
namespace collinear {
// Retain seed context on both sides of an unpaired interval. A pre-existing
// relation can support an extension but never yields a second occupied pair.
inline std::vector<char> near_holes(const std::vector<bool>& used) {
    const int n = int(used.size());
    std::vector<char> nearby(n);
    int previous = 0;
    for (int i = 0; i < n;) {
        if (used[i]) {
            ++i;
            continue;
        }
        int begin = i;
        while (i < n && !used[i])
            ++i;
        if (i - begin < 3)
            continue;
        int lo = std::max({previous, 0, begin - 40}), hi = std::min(n, i + 40);
        if (lo < hi)
            std::fill(nearby.begin() + lo, nearby.begin() + hi, 1);
        previous = hi;
    }
    return nearby;
}
inline std::vector<FreeHit> context_islands(const std::string& q, const std::string& t,
                                            const std::vector<bool>& uq,
                                            const std::vector<bool>& ut) {
    constexpr int k = 11;
    auto keys = competitive::forward_keys(q, k);
    auto eligible = near_holes(uq), target_eligible = near_holes(ut);
    for (int i = 0; i < int(keys.size()); ++i)
        if (!eligible[i])
            keys[i] = UINT32_MAX;
    competitive::SeedLookup lookup(keys);
    auto rc = competitive::revcomp(t);
    std::vector<FreeHit> hits;
    for (bool rev : {false, true}) {
        const auto& target = rev ? rc : t;
        auto words = competitive::forward_keys(target, k);
        std::vector<int> ends(q.size() + t.size() + 1, -1);
        int examined = 0;
        for (int y = 0; y + k <= int(t.size()) && examined < 1200000; ++y) {
            if (!target_eligible[rev ? t.size() - y - k : y] || words[y] == UINT32_MAX)
                continue;
            auto slot = lookup.find(words[y]);
            if (!slot || slot->count > 24)
                continue;
            for (int x = slot->head; x >= 0; x = lookup.next[x]) {
                auto& end = ends[int(q.size()) + y - x];
                if (x < end)
                    continue;
                ++examined;
                int left = 0, right = 0, score = 0;
                for (int i = 0; i < k; ++i)
                    score += competitive::substitution(q[x + i], target[y + i]);
                for (int dir : {-1, 1}) {
                    int best = 0, gain = 0;
                    for (int i = 1; i <= 512; ++i) {
                        int d = dir < 0 ? -i : k - 1 + i, a = x + d, b = y + d;
                        if (a < 0 || b < 0 || a >= int(q.size()) || b >= int(t.size()))
                            break;
                        gain += competitive::substitution(q[a], target[b]);
                        if (gain > best) {
                            best = gain;
                            (dir < 0 ? left : right) = i;
                        }
                        if (best - gain > 950)
                            break;
                    }
                    score += best;
                }
                end = x + k + right;
                if (score < 2600)
                    continue;
                int a = x - left, b = y - left, n = k + left + right, free = 0, match = 0;
                for (int i = 0; i < n; ++i)
                    if (!uq[a + i] && !ut[rev ? t.size() - 1 - b - i : b + i]) {
                        ++free;
                        match += q[a + i] == target[b + i];
                    }
                if (free >= 4 && 2 * match >= free && hits.size() < 16000 &&
                    competitive::diverse(std::string_view(q).substr(a, n)))
                    hits.push_back({a, b, n, score, rev});
            }
        }
    }
    std::sort(hits.begin(), hits.end(), [](auto a, auto b) {
        return std::make_tuple(-a.score, a.q, a.t, a.reverse) <
               std::make_tuple(-b.score, b.q, b.t, b.reverse);
    });
    return hits;
}
}  // namespace collinear
