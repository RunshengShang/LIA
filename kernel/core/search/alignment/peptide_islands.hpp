#pragma once
// Reuse existing spaced peptide seeds. Rank by residues outside the seed so
// a single high-complexity hit can nominate a short exon. Verify its gapped
// translation locally and admit only previously unused coordinates.
inline int peptide_islands(const std::vector<Orf>& entries,
                           const std::map<std::pair<int, int>, ProteinHits>& votes, Ledger& map) {
    struct Peak {
        int score, ia, ib, i, j;
    };
    std::vector<Peak> peaks;
    for (auto const& [ids, v] : votes) {
        const auto& a = entries[ids.first];
        const auto& b = entries[ids.second];
        int best = 0, bi = 0, bj = 0;
        for (auto [i, j] :
             {std::pair<int, int>{v.x, v.y}, std::pair<int, int>{v.last_x, v.last_y}}) {
            int flanks = 0;
            for (int step : {-1, 1}) {
                int sum = 0, high = 0;
                for (int k = 0; k < 14; ++k) {
                    int d = step < 0 ? -1 - k : 6 + k, l = i + d, r = j + d;
                    if (l < 0 || r < 0 || l >= int(a.peptide.size()) || r >= int(b.peptide.size()))
                        break;
                    sum += protein_splice::score_aa(a.peptide[l], b.peptide[r]);
                    high = std::max(high, sum);
                    if (sum + 9 < high)
                        break;
                }
                flanks += high;
            }
            if (flanks > best) {
                best = flanks;
                bi = i;
                bj = j;
            }
        }
        if (best >= 18)
            peaks.push_back({best, ids.first, ids.second, bi, bj});
    }
    std::stable_sort(peaks.begin(), peaks.end(),
                     [](const auto& a, const auto& b) { return a.score > b.score; });
    int budget = 350000, gain = 0;
    for (auto p : peaks) {
        const auto& a = entries[p.ia];
        const auto& b = entries[p.ib];
        int x = std::max(p.i - 48, 0), y = std::max(p.j - 48, 0);
        int m = std::min(p.i + 54, int(a.peptide.size())) - x,
            n = std::min(p.j + 54, int(b.peptide.size())) - y;
        if (m * n > budget)
            continue;
        budget -= m * n;
        auto tr = local(std::string_view(a.peptide).substr(x, m),
                        std::string_view(b.peptide).substr(y, n));
        if (tr.score < 52 || tr.codons.size() < 12)
            continue;
        int len = int(tr.codons.size()), syn = 0;
        bool seed = false;
        std::vector<int> sub(len), ident(len);
        for (int k = 0; k < len; ++k) {
            auto [l, r] = tr.codons[k];
            l += x;
            r += y;
            seed |= l == p.i && r == p.j;
            sub[k] = protein_splice::score_aa(a.peptide[l], b.peptide[r]);
            ident[k] = a.peptide[l] == b.peptide[r];
            if (ident[k]) {
                bool diff = false;
                for (int z = 0; z < 3; ++z)
                    diff |= !map.same({physical(a.start + 3 * l + z, map.q.size(), a.reverse),
                                       physical(b.start + 3 * r + z, map.t.size(), b.reverse),
                                       a.reverse != b.reverse});
                syn += diff;
            }
        }
        if (!seed || syn < 2)
            continue;
        for (int k = 0; k < len; ++k) {
            int l = std::max(0, k - 5), r = std::min(len, k + 6), positive = 0, same = 0, total = 0;
            for (int z = l; z < r; ++z) {
                positive += sub[z] > 0;
                same += ident[z];
                total += sub[z];
            }
            if (2 * positive < r - l || 3 * same < r - l || total < 2 * (r - l))
                continue;
            auto [i, j] = tr.codons[k];
            std::vector<Point> novel;
            for (int z = 0; z < 3; ++z) {
                Point v{physical(a.start + 3 * (x + i) + z, map.q.size(), a.reverse),
                        physical(b.start + 3 * (y + j) + z, map.t.size(), b.reverse),
                        a.reverse != b.reverse};
                if (map.to[v.q] < 0 && map.from[v.t] < 0)
                    novel.push_back(v);
                else if (!map.agrees(v)) {
                    novel.clear();
                    break;
                }
            }
            gain += map.add(novel);
        }
    }
    return gain;
}
