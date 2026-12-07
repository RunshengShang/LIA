#pragma once
namespace domain_refine {
struct SeedLocation {
    int orf, aa;
};
struct ProteinHits {
    int x, y, last_x, last_y, count;
};
#include <alignment/peptide_islands.hpp>
inline unsigned spaced_key(const std::string& s, int i) {
    // Four specified residues. Suppress compositionally degenerate seeds.
    unsigned key = 0, letters = 0;
    for (int d : {0, 1, 3, 5}) {
        unsigned a = s[i + d] - 'A';
        key = (key << 5) | a;
        letters |= 1u << a;
    }
    return __builtin_popcount(letters) >= 3 ? key : UINT32_MAX;
}
inline int unpaired_domains(const std::vector<Orf>& entries, Ledger& map) {
    const int nq = map.q.size(), nt = map.t.size();
    std::vector<int> left(nq, -1), right(nq, -1);
    int last = -1;
    for (int x = 0; x < nq; ++x) {
        if (map.to[x] >= 0)
            last = x;
        left[x] = last;
    }
    last = -1;
    for (int x = nq - 1; x >= 0; --x) {
        if (map.to[x] >= 0)
            last = x;
        right[x] = last;
    }
    std::unordered_map<unsigned, std::vector<SeedLocation>> index;
    for (int a = 0; a < int(entries.size()); ++a) {
        const auto& e = entries[a];
        if (!e.source_q)
            continue;
        for (int i = 0; i + 5 < int(e.peptide.size()); ++i) {
            int x = physical(e.start + 3 * i, nq, e.reverse);
            if (map.to[x] >= 0 && map.to[physical(e.start + 3 * i + 8, nq, e.reverse)] >= 0 &&
                map.to[physical(e.start + 3 * i + 16, nq, e.reverse)] >= 0)
                continue;
            unsigned key = spaced_key(e.peptide, i);
            if (key == UINT32_MAX)
                continue;
            auto& bucket = index[key];
            if (bucket.size() < 9)
                bucket.push_back({a, i});
        }
    }
    if (index.empty())
        return 0;
    std::map<std::pair<int, int>, ProteinHits> votes;
    for (int b = 0; b < int(entries.size()); ++b) {
        const auto& e = entries[b];
        if (e.source_q)
            continue;
        for (int j = 0; j + 5 < int(e.peptide.size()); ++j) {
            int y = physical(e.start + 3 * j, nt, e.reverse);
            if (map.from[y] >= 0 && map.from[physical(e.start + 3 * j + 8, nt, e.reverse)] >= 0 &&
                map.from[physical(e.start + 3 * j + 16, nt, e.reverse)] >= 0)
                continue;
            auto it = index.find(spaced_key(e.peptide, j));
            if (it == index.end() || it->second.size() > 8)
                continue;
            for (auto hit : it->second) {
                const auto& a = entries[hit.orf];
                bool rev = a.reverse != e.reverse;
                int x = physical(a.start + 3 * hit.aa, nq, a.reverse);
                auto nearby = [&](int anchor) {
                    return anchor >= 0 && std::abs(anchor - x) <= 24000 && map.rev[anchor] == rev &&
                           std::abs(map.to[anchor] - y - (rev ? x - anchor : anchor - x)) <= 16000;
                };
                if (!nearby(left[x]) && !nearby(right[x]))
                    continue;
                auto key = std::make_pair(hit.orf, b);
                auto iter = votes.find(key);
                if (iter == votes.end()) {
                    votes.emplace(key, ProteinHits{hit.aa, j, hit.aa, j, 1});
                    continue;
                }
                auto& v = iter->second;
                if (hit.aa > v.last_x + 2 && j > v.last_y + 2 &&
                    std::abs((hit.aa - v.last_x) - (j - v.last_y)) <= 48) {
                    ++v.count;
                    v.last_x = hit.aa;
                    v.last_y = j;
                }
            }
        }
    }
    using Job = std::tuple<int, int, int, ProteinHits>;
    std::vector<Job> jobs;
    for (const auto& [ab, v] : votes)
        if (v.count >= 2)
            jobs.emplace_back(-v.count, ab.first, ab.second, v);
    std::sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) {
        return std::tie(std::get<0>(a), std::get<1>(a), std::get<2>(a)) <
               std::tie(std::get<0>(b), std::get<1>(b), std::get<2>(b));
    });
    int gain = 0;
    long long budget = 4000000;
    for (const auto& [neg, ia, ib, v] : jobs) {
        const auto& a = entries[ia];
        const auto& b = entries[ib];
        int x = std::max(0, v.x - 64), xe = std::min(int(a.peptide.size()), v.last_x + 70);
        int y = std::max(0, v.y - 64), ye = std::min(int(b.peptide.size()), v.last_y + 70);
        long long cost = 1LL * (xe - x) * (ye - y);
        if (cost > budget)
            continue;
        budget -= cost;
        auto tr = local(std::string_view(a.peptide).substr(x, xe - x),
                        std::string_view(b.peptide).substr(y, ye - y));
        if (tr.score < 62 || tr.codons.size() < 16)
            continue;
        int ident = 0, syn = 0;
        unsigned letters = 0;
        for (auto [l, r] : tr.codons)
            if (a.peptide[x + l] == b.peptide[y + r]) {
                ++ident;
                letters |= 1u << (a.peptide[x + l] - 'A');
                bool different = false;
                for (int k = 0; k < 3; ++k)
                    different |= !map.same({physical(a.start + 3 * (x + l) + k, nq, a.reverse),
                                            physical(b.start + 3 * (y + r) + k, nt, b.reverse),
                                            a.reverse != b.reverse});
                syn += different;
            }
        if (syn < 2 || 5LL * ident < 2LL * static_cast<long long>(tr.codons.size()) ||
            __builtin_popcount(letters) < 6)
            continue;
        gain += domain_refine::apply(a, b, x, y, tr, map);
    }
    return gain;
}
}  // namespace domain_refine
