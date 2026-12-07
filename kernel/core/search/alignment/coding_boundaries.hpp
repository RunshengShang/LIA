#pragma once
struct ExonEnd {
    int boundary, signal, phase;
};
inline std::vector<ExonEnd> exon_ends(const Orf& e, const std::string& seq, int pivot, bool left) {
    std::vector<ExonEnd> out;
    int lower = left ? std::max(0, pivot - 48) : pivot + 1;
    int upper = left ? pivot - 1 : std::min(int(e.peptide.size()) + 1, pivot + 48);
    for (int u = lower; u <= upper; ++u) {
        int pos = e.start + 3 * u;
        if (pos < 0 || pos > int(seq.size()))
            continue;
        if (left && u < int(e.peptide.size()) && e.peptide[u] == 'M')
            out.push_back({u, 1, 0});
        if (!left && u == int(e.peptide.size()) + 1 && pos >= 3 &&
            protein_splice::aa(seq, pos - 3) == '*')
            out.push_back({u, 2, 0});
        if (u > int(e.peptide.size()))
            continue;
        for (int phase = 0; phase < 3; ++phase) {
            int cut = left ? pos - phase : pos + phase;
            if (cut < 10 || cut + 6 > int(seq.size()))
                continue;
            if (left && seq.compare(cut - 2, 2, "AG") == 0) {
                int pyr = 0;
                for (int i = cut - 10; i < cut - 2; ++i)
                    pyr += seq[i] == 'C' || seq[i] == 'T';
                if (pyr >= 6)
                    out.push_back({u, 3, phase});
            }
            if (!left && seq.compare(cut, 2, "GT") == 0 &&
                (seq[cut + 2] == 'A' || seq[cut + 2] == 'G') &&
                (seq[cut + 3] == 'A' || seq[cut + 4] == 'G'))
                out.push_back({u, 4, phase});
        }
    }
    return out;
}
inline int complete_boundaries(const Orf& a, const Orf& b, int qa, int tb, const Trace& trace,
                               Ledger& map) {
    auto* memo = protein_splice::OrfMemo::active;
    const auto& query = a.reverse ? memo->qr : map.q;
    const auto& target = b.reverse ? memo->tr : map.t;
    int gain = 0;
    for (bool left : {true, false}) {
        auto edge = left ? trace.codons.front() : trace.codons.back();
        int x = qa + edge.first + (!left), y = tb + edge.second + (!left);
        auto qends = exon_ends(a, query, x, left), tends = exon_ends(b, target, y, left);
        struct Choice {
            ExonEnd q, t;
            int rank;
        };
        std::vector<Choice> choices;
        for (auto l : qends)
            for (auto r : tends) {
                if (l.signal != r.signal || l.phase != r.phase)
                    continue;
                int m = std::abs(l.boundary - x), n = std::abs(r.boundary - y);
                if (std::abs(m - n) > std::min(m, n) / 2 + 3)
                    continue;
                choices.push_back({l, r, 8 * std::abs(m - n) + m + n + (l.signal >= 3 ? 20 : 0)});
            }
        std::stable_sort(choices.begin(), choices.end(),
                         [](auto l, auto r) { return l.rank < r.rank; });
        int best = 0;
        std::vector<Point> selected;
        for (std::size_t k = 0; k < choices.size() && k < 6; ++k) {
            auto c = choices[k];
            int l = std::min(x, c.q.boundary), r = std::min(y, c.t.boundary);
            int m = std::abs(x - c.q.boundary), n = std::abs(y - c.t.boundary);
            if (!unclaimed_span(map.to, a, l, l + m) || !unclaimed_span(map.from, b, r, r + n))
                continue;
            auto qs = query.substr(a.start + 3 * l, 3 * m),
                 ts = target.substr(b.start + 3 * r, 3 * n);
            auto aligned = endpoint_recovery::align(qs, ts);
            if (aligned.ops.empty())
                continue;
            int ident = 0, pos = 0, paired = 0, score = 0;
            std::vector<Point> proposal;
            for (char op : aligned.ops) {
                if (op == 'M') {
                    char u = protein_splice::aa(query, a.start + 3 * l),
                         v = protein_splice::aa(target, b.start + 3 * r);
                    int sub = u == '*' && v == '*' ? 3 : protein_splice::score_aa(u, v);
                    ident += u == v;
                    pos += sub > 0;
                    ++paired;
                    score += sub;
                    for (int z = 0; z < 3; ++z)
                        proposal.push_back({physical(a.start + 3 * l + z, map.q.size(), a.reverse),
                                            physical(b.start + 3 * r + z, map.t.size(), b.reverse),
                                            a.reverse != b.reverse});
                }
                l += op != 'D';
                r += op != 'I';
            }
            if (!paired || 3 * ident < paired || 2 * pos < paired || score < paired)
                continue;
            if (c.q.signal >= 3 && (paired < 4 || ident < 2))
                continue;
            int merit = score - 3 * std::abs(m - n) + (c.q.signal < 3 ? 3 : 0);
            if (merit > best) {
                best = merit;
                selected = std::move(proposal);
            }
        }
        gain += map.add(selected);
    }
    return gain;
}
