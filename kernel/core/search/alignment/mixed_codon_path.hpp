#pragma once
// Included inside domain_refine, after CodingAxis. A path can cross a
// substitution or a one-base indel, then regain in-frame codon evidence.
inline int mixed_codon_path(const CodingAxis& a, const CodingAxis& b, int x, int y, int m, int n,
                            Ledger& map, int& budget) {
    int rows = 3 * m, cols = 3 * n, w = cols + 1, cells = (rows + 1) * w;
    if (cells > budget || std::max(m, n) > 70 || std::min(m, n) < 2)
        return 0;
    int qlo = std::min(a.pos(x), a.pos(x + m - 1, 2)),
        tlo = std::min(b.pos(y), b.pos(y + n - 1, 2));
    bool rev = a.orf.reverse != b.orf.reverse;
    int count = 0, ident = 0;
    for (int u = qlo; u < qlo + rows; ++u) {
        int z = map.to[u];
        if (z < 0)
            continue;
        if (z < tlo || z >= tlo + cols || map.rev[u] != rev)
            return 0;
        ++count;
        ident += map.same({u, z, rev});
    }
    if (count >= std::min(rows, cols))
        return 0;
    for (int z = tlo; z < tlo + cols; ++z) {
        int u = map.from[z];
        if (u >= 0 && (u < qlo || u >= qlo + rows))
            return 0;
    }
    budget -= cells;
    std::string q, t;
    for (int i = 0; i < rows; ++i)
        q += a.base(x + i / 3, i % 3);
    for (int j = 0; j < cols; ++j)
        t += b.base(y + j / 3, j % 3);
    if (q.find_first_not_of("ACGT") != std::string::npos ||
        t.find_first_not_of("ACGT") != std::string::npos)
        return 0;
    const int neg = -1000000, open = 14;
    std::vector<int> dp(cells, neg), vertical(w, neg);
    std::vector<unsigned char> trace(cells);
    dp[0] = 0;
    for (int j = 1; j <= cols; ++j)
        dp[j] = -open - j + 1;
    for (int i = 1; i <= rows; ++i) {
        int h = neg;
        dp[i * w] = -open - i + 1;
        for (int j = 1; j <= cols; ++j) {
            int u = i * w + j;
            bool ev = vertical[j] - 1 > dp[u - w] - open, eh = h - 1 > dp[u - 1] - open;
            vertical[j] = std::max(vertical[j] - 1, dp[u - w] - open);
            h = std::max(h - 1, dp[u - 1] - open);
            int diag = dp[u - w - 1] + (q[i - 1] == t[j - 1] ? 4 : -3), codon = neg;
            if (i % 3 == 0 && j % 3 == 0) {
                int aa = protein_splice::score_aa(a.orf.peptide[x + i / 3 - 1],
                                                  b.orf.peptide[y + j / 3 - 1]);
                int bases =
                    (q[i - 1] == t[j - 1]) + (q[i - 2] == t[j - 2]) + (q[i - 3] == t[j - 3]);
                codon = dp[u - 3 * w - 3] + 4 * bases + aa + 1;
            }
            int best = std::max({diag, codon, vertical[j], h});
            dp[u] = best;
            trace[u] = (best == codon         ? 4
                        : best == diag        ? 1
                        : best == vertical[j] ? 2
                                              : 3) |
                       (ev ? 8 : 0) | (eh ? 16 : 0);
        }
    }
    int i = rows, j = cols, state = 0, agree = 0, matched = 0, codons = 0, positive = 0;
    std::vector<Point> next;
    while (i && j) {
        int v = trace[i * w + j];
        if (!state)
            state = v & 7;
        if (state == 2) {
            --i;
            state = (v & 8) ? 2 : 0;
            continue;
        }
        if (state == 3) {
            --j;
            state = (v & 16) ? 3 : 0;
            continue;
        }
        int step = state == 4 ? 3 : 1;
        if (step == 3) {
            ++codons;
            positive += protein_splice::score_aa(a.orf.peptide[x + i / 3 - 1],
                                                 b.orf.peptide[y + j / 3 - 1]) > 0;
        }
        for (int z = 0; z < step; ++z) {
            --i;
            --j;
            Point p{a.pos(x + i / 3, i % 3), b.pos(y + j / 3, j % 3), rev};
            agree += map.agrees(p);
            matched += map.same(p);
            next.push_back(p);
        }
        state = 0;
    }
    int added = int(next.size()) - count;
    if (added <= 0 || codons < 2 || 2 * positive < codons || matched + added / 3 < ident ||
        5 * matched < 2 * int(next.size()))
        return 0;
    for (int u = qlo; u < qlo + rows; ++u)
        if (map.terminal[u] && map.to[u] >= 0 &&
            std::none_of(next.begin(), next.end(),
                         [&](Point p) { return p.q == u && map.agrees(p); }))
            return 0;
    for (int u = qlo; u < qlo + rows; ++u)
        if (map.to[u] >= 0) {
            map.from[map.to[u]] = -1;
            map.to[u] = -1;
        }
    for (auto p : next) {
        map.to[p.q] = p.t;
        map.from[p.t] = p.q;
        map.rev[p.q] = p.reverse;
    }
    return added;
}
