#pragma once
namespace standalone {
// Keep a corroborated translated path intact through an indel when clipping
// individual columns would destroy its reading frame. Do not displace exact
// DNA cores, external loci, or a better-supported nucleotide explanation.
inline int exchange_protein(const std::string& q, const std::string& t,
                            const RelationPaths& candidates, RelationPaths& primary) {
    if (candidates.empty())
        return 0;
    auto old = competitive_points(primary);
    std::vector<int> to(q.size(), -1), from(t.size(), -1);
    std::vector<bool> rev(q.size()), locked(q.size());
    auto same = [&](int x, int y, bool r) {
        return q[x] == (r ? competitive::complement(t[y]) : t[y]) && competitive::base(q[x]) >= 0;
    };
    for (auto p : old) {
        to[p.q] = p.t;
        from[p.t] = p.q;
        rev[p.q] = p.reverse;
    }
    for (std::size_t i = 0; i < old.size();) {
        auto p = old[i];
        if (!same(p.q, p.t, p.reverse)) {
            ++i;
            continue;
        }
        auto j = i + 1;
        while (j < old.size() && old[j].q == old[j - 1].q + 1 && old[j].reverse == p.reverse &&
               old[j].t == old[j - 1].t + (p.reverse ? -1 : 1) &&
               same(old[j].q, old[j].t, p.reverse))
            ++j;
        if (j - i >= 12)
            std::fill(locked.begin() + p.q, locked.begin() + old[j - 1].q + 1, true);
        i = j;
    }
    int total = 0;
    for (const auto& p : candidates) {
        if (p.qe - p.qs < 72 || p.te - p.ts < 72)
            continue;
        auto proposal = competitive_points({p});
        int concordant = 0, matched = 0;
        bool consistent = true;
        std::vector<int> evict;
        for (auto z : proposal) {
            if (to[z.q] == z.t && rev[z.q] == z.reverse) {
                ++concordant;
                continue;
            }
            matched += same(z.q, z.t, z.reverse);
            if (to[z.q] >= 0)
                evict.push_back(z.q);
            if (from[z.t] >= 0)
                evict.push_back(from[z.t]);
        }
        if (concordant < 36 || 3LL * concordant < static_cast<long long>(proposal.size()))
            continue;
        std::sort(evict.begin(), evict.end());
        evict.erase(std::unique(evict.begin(), evict.end()), evict.end());
        int gain = int(proposal.size()) - concordant - int(evict.size()), original_matches = 0;
        if (gain < 1)
            continue;
        for (int x : evict) {
            consistent &= !locked[x] && rev[x] == p.reverse && x >= p.qs && x < p.qe &&
                          to[x] >= p.ts && to[x] < p.te;
            original_matches += same(x, to[x], rev[x]);
        }
        if (!consistent || matched < original_matches)
            continue;
        for (int x : evict) {
            from[to[x]] = -1;
            to[x] = -1;
        }
        for (auto z : proposal) {
            to[z.q] = z.t;
            from[z.t] = z.q;
            rev[z.q] = z.reverse;
        }
        total += gain;
    }
    if (total) {
        old.clear();
        for (int x = 0; x < int(q.size()); ++x)
            if (to[x] >= 0)
                old.push_back({x, to[x], rev[x]});
        primary = compact_output(competitive_paths(old));
    }
    return total;
}
}  // namespace standalone
