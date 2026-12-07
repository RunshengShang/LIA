#pragma once
// Included inside domain_refine. A local protein trace may cross a hole even
// when contiguous identical peptide words are absent. Use observed synonymous
// codons on *both* sides as anchors, and only add previously unassigned bases.
inline int anchored_codon_gaps(const Orf& a, const Orf& b, int qa, int tb, const Trace& trace,
                               Ledger& map) {
    if (trace.score < 55 || trace.codons.size() < 16)
        return 0;
    const bool rev = a.reverse != b.reverse;
    int last_anchor = -1, gain = 0;
    for (int h = 0; h < int(trace.codons.size()); ++h) {
        auto [i, j] = trace.codons[h];
        i += qa;
        j += tb;
        if (a.peptide[i] != b.peptide[j])
            continue;
        bool agreed = true, synonymous = false;
        auto point = [&](int ia, int ib, int k) {
            return Point{physical(a.start + 3 * ia + k, map.q.size(), a.reverse),
                         physical(b.start + 3 * ib + k, map.t.size(), b.reverse), rev};
        };
        for (int k = 0; k < 3; ++k) {
            auto p = point(i, j, k);
            agreed &= map.agrees(p);
            synonymous |= !map.same(p);
        }
        if (!agreed || !synonymous)
            continue;
        int left = last_anchor;
        last_anchor = h;
        if (left < 0 || h - left < 3 || h - left > 28)
            continue;
        auto [u, v] = trace.codons[left];
        if (i - qa - u > 30 || j - tb - v > 30)
            continue;
        std::vector<Point> novel;
        int positive = 0, ident = 0;
        for (int z = left + 1; z < h; ++z) {
            auto [l, r] = trace.codons[z];
            l += qa;
            r += tb;
            char aa = a.peptide[l], bb = b.peptide[r];
            ident += aa == bb;
            positive += protein_splice::score_aa(aa, bb) > 0;
            for (int k = 0; k < 3; ++k) {
                auto p = point(l, r, k);
                if (map.to[p.q] < 0 && map.from[p.t] < 0)
                    novel.push_back(p);
            }
        }
        int span = h - left - 1;
        if (!novel.empty() && 3 * positive >= 2 * span && 3 * ident >= span)
            gain += map.add(novel);
    }
    return gain;
}
