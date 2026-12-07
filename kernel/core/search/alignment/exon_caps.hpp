#pragma once
struct ExonCap {
    int cut, signal, phase;
};
inline std::vector<ExonCap> candidate_caps(const CodingAxis& a, const std::string& oriented,
                                           int pivot, bool upstream) {
    std::vector<ExonCap> caps;
    for (int d = 1; d <= 160; ++d) {
        int cut = pivot + (upstream ? -d : d);
        if (cut < 0 || cut > int(a.orf.peptide.size()))
            break;
        int u = a.orf.start + 3 * cut;
        if (upstream && cut < int(a.orf.peptide.size()) && a.orf.peptide[cut] == 'M')
            caps.push_back({cut, 0, 0});
        if (!upstream && u + 3 <= int(oriented.size()) && protein_splice::aa(oriented, u) == '*')
            caps.push_back({cut, 1, 0});
        for (int phase = 0; phase < 3; ++phase) {
            int z = u + (upstream ? -phase : phase);
            if (z < 10 || z + 6 > int(oriented.size()))
                continue;
            if (upstream && oriented.compare(z - 2, 2, "AG") == 0) {
                int pyr = 0;
                for (int k = z - 10; k < z - 2; ++k)
                    pyr += oriented[k] == 'C' || oriented[k] == 'T';
                if (pyr >= 6)
                    caps.push_back({cut, 2, phase});
            } else if (!upstream && oriented.compare(z, 2, "GT") == 0 &&
                       (oriented[z + 2] == 'A' || oriented[z + 2] == 'G'))
                caps.push_back({cut, 3, phase});
        }
    }
    return caps;
}
inline int anchored_exon_caps(const Orf& oa, const Orf& ob, int iq, int jt, bool upstream,
                              protein_splice::OrfMemo& memo, Ledger& map, int& budget) {
    CodingAxis a{oa, map.q}, b{ob, map.t};
    int x = iq + !upstream, y = jt + !upstream;
    const auto& qs = oa.reverse ? memo.qr : map.q;
    const auto& ts = ob.reverse ? memo.tr : map.t;
    auto qs_caps = candidate_caps(a, qs, x, upstream), ts_caps = candidate_caps(b, ts, y, upstream);
    struct Candidate {
        int q, t, m, n, rank;
    };
    std::vector<Candidate> choices;
    for (auto l : qs_caps)
        for (auto r : ts_caps) {
            if (l.signal != r.signal || l.phase != r.phase)
                continue;
            int m = std::abs(x - l.cut), n = std::abs(y - r.cut), k = std::min({m, n, 10});
            if (k < 3 || std::max(m, n) > 2 * std::min(m, n) + 6)
                continue;
            int u = upstream ? l.cut : l.cut - k, v = upstream ? r.cut : r.cut - k;
            int score = 0, ident = 0, positive = 0, novel = 0;
            for (int i = 0; i < k; ++i) {
                char qa = oa.peptide[u + i], ta = ob.peptide[v + i];
                int s = protein_splice::score_aa(qa, ta);
                score += s;
                positive += s > 0;
                ident += qa == ta;
                novel += map.to[a.pos(u + i)] < 0 || map.from[b.pos(v + i)] < 0;
            }
            if (!novel || 2 * positive < k || 4 * ident < k || score < k)
                continue;
            choices.push_back({std::min(l.cut, x), std::min(r.cut, y), m, n,
                               score * 3 - std::abs(m - n) + (l.signal < 2 ? 6 : 0)});
        }
    std::stable_sort(choices.begin(), choices.end(),
                     [](auto a, auto b) { return a.rank > b.rank; });
    for (std::size_t i = 0; i < choices.size() && i < 3; ++i) {
        const auto& c = choices[i];
        int cost = c.m * c.n;
        if (cost > budget)
            continue;
        budget -= cost;
        int gain = codon_rectangle(a, b, c.q, c.t, c.m, c.n, map);
        if (gain)
            return gain;
    }
    return 0;
}
