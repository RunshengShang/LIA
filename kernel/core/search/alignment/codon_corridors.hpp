#pragma once
// Included in standalone::domain_refine. Fix two observed homologous codons,
// then optimize the interior in codon units. Nucleotide likelihood breaks
// protein ties between synonymous codons.
struct CodingAxis {
    const Orf& orf;
    const std::string& dna;
    int pos(int i, int k = 0) const {
        return physical(orf.start + 3 * i + k, dna.size(), orf.reverse);
    }
    char base(int i, int k) const {
        char c = dna[pos(i, k)];
        return orf.reverse ? competitive::complement(c) : c;
    }
};
#include <alignment/mixed_codon_path.hpp>
inline int joint_score(const CodingAxis& a, const CodingAxis& b, int i, int j) {
    int matches = 0;
    for (int k = 0; k < 3; ++k)
        matches += a.base(i, k) == b.base(j, k);
    return 2 * protein_splice::score_aa(a.orf.peptide[i], b.orf.peptide[j]) + matches * 2 - 2;
}
inline int codon_rectangle(const CodingAxis& a, const CodingAxis& b, int x, int y, int m, int n,
                           Ledger& map) {
    const bool rev = a.orf.reverse != b.orf.reverse;
    auto point = [&](int i, int j, int k) { return Point{a.pos(x + i, k), b.pos(y + j, k), rev}; };
    int old_pairs = 0, old_matches = 0;
    const int tl = std::min(b.pos(y), b.pos(y + n - 1, 2)), th = tl + 3 * n;
    const int ql = std::min(a.pos(x), a.pos(x + m - 1, 2)), qh = ql + 3 * m;
    for (int u = ql; u < qh; ++u)
        if (map.to[u] >= 0) {
            if (map.rev[u] != rev || map.to[u] < tl || map.to[u] >= th)
                return 0;
            ++old_pairs;
            old_matches += map.same({u, map.to[u], rev});
        }
    for (int z = tl; z < th; ++z)
        if (map.from[z] >= 0 && (map.from[z] < ql || map.from[z] >= qh))
            return 0;
    if (old_pairs == 3 * std::min(m, n))
        return 0;
    const int w = n + 1, neg = -100000;
    std::vector<int> prev(w), row(w), vert(w, neg);
    std::vector<unsigned char> trace((m + 1) * w);
    for (int j = 1; j < w; ++j)
        prev[j] = -22 - 2 * (j - 1);
    for (int i = 1; i <= m; ++i) {
        row[0] = -22 - 2 * (i - 1);
        int horiz = neg;
        for (int j = 1; j <= n; ++j) {
            int diag = prev[j - 1] + joint_score(a, b, x + i - 1, y + j - 1);
            bool ev = vert[j] - 2 > prev[j] - 22, eh = horiz - 2 > row[j - 1] - 22;
            vert[j] = ev ? vert[j] - 2 : prev[j] - 22;
            horiz = eh ? horiz - 2 : row[j - 1] - 22;
            row[j] = std::max({diag, vert[j], horiz});
            trace[i * w + j] = (row[j] == diag      ? 1
                                : row[j] == vert[j] ? 2
                                                    : 3) |
                               (ev ? 4 : 0) | (eh ? 8 : 0);
        }
        row.swap(prev);
    }
    int state = 0, i = m, j = n, matches = 0, positive = 0;
    std::vector<Point> proposal;
    while (i && j) {
        int z = trace[i * w + j];
        if (!state)
            state = z & 3;
        if (state == 2) {
            --i;
            state = z & 4 ? 2 : 0;
            continue;
        }
        if (state == 3) {
            --j;
            state = z & 8 ? 3 : 0;
            continue;
        }
        --i;
        --j;
        state = 0;
        positive += protein_splice::score_aa(a.orf.peptide[x + i], b.orf.peptide[y + j]) > 0;
        for (int k = 0; k < 3; ++k) {
            auto p = point(i, j, k);
            matches += map.same(p);
            proposal.push_back(p);
        }
    }
    if (int(proposal.size()) <= old_pairs || 9 * positive < int(proposal.size()) ||
        matches < old_matches)
        return 0;
    return map.add(proposal);
}
inline int repair_codon_corridors(const Orf& oa, const Orf& ob, int first, int last, Ledger& map,
                                  int& remaining, int& nucleotide_cells) {
    CodingAxis a{oa, map.q}, b{ob, map.t};
    bool rev = oa.reverse != ob.reverse;
    int left = -1, other = -1, run = 0, last_target = -2, gain = 0;
    for (int i = first; i <= last; ++i) {
        int u = a.pos(i), v = map.to[u], j = -1;
        if (v >= 0 && map.rev[u] == rev) {
            int d = physical(v, map.t.size(), ob.reverse) - ob.start;
            if (d >= 0 && d % 3 == 0 && d / 3 < int(ob.peptide.size()))
                j = d / 3;
        }
        if (j < 0 || oa.peptide[i] != ob.peptide[j] ||
            !map.agrees({a.pos(i, 1), b.pos(j, 1), rev}) ||
            !map.agrees({a.pos(i, 2), b.pos(j, 2), rev})) {
            run = 0;
            continue;
        }
        run = (run && j == last_target + 1) ? run + 1 : 1;
        last_target = j;
        if (run < 2)
            continue;
        if (run == 2 && left >= 0) {
            int m = i - left - 2, n = j - other - 2;
            if (m > 0 && n > 0 && std::max(m, n) <= 100 && m * n <= remaining) {
                remaining -= m * n;
                gain += codon_rectangle(a, b, left + 1, other + 1, m, n, map);
                gain += mixed_codon_path(a, b, left + 1, other + 1, m, n, map, nucleotide_cells);
            }
        }
        left = i;
        other = j;
    }
    return gain;
}
