#pragma once
// An equal-size local exchange can fix a reading-frame error without changing
// the number of genomic pairs. Check the displaced triplet in its existing
// frame, nucleotide support and pre-existing exact terminal codons.
inline int exchange_codon(const CodingAxis& a, const CodingAxis& b, int i, int j, Ledger& map) {
    bool rev = a.orf.reverse != b.orf.reverse;
    std::array<Point, 3> ps;
    std::vector<int> removed;
    int different = 0, ident = 0;
    for (int k = 0; k < 3; ++k) {
        auto p = Point{a.pos(i, k), b.pos(j, k), rev};
        ps[k] = p;
        if (map.agrees(p))
            continue;
        ++different;
        ident += map.same(p);
        if (map.to[p.q] >= 0) {
            if (map.rev[p.q] != rev || std::abs(map.to[p.q] - p.t) > 48)
                return 0;
            removed.push_back(p.q);
        }
        if (map.from[p.t] >= 0) {
            int u = map.from[p.t];
            if (map.rev[u] != rev || std::abs(u - p.q) > 48)
                return 0;
            removed.push_back(u);
        }
    }
    if (!different)
        return 0;
    std::sort(removed.begin(), removed.end());
    removed.erase(std::unique(removed.begin(), removed.end()), removed.end());
    if (int(removed.size()) > different)
        return 0;
    int old_ident = 0;
    for (int u : removed) {
        if (map.terminal[u])
            return 0;
        old_ident += map.same({u, map.to[u], rev});
        int v = physical(u, map.q.size(), a.orf.reverse) - a.orf.start;
        if (v < 0 || v / 3 >= int(a.orf.peptide.size()))
            return 0;
        int off = v / 3, t = map.to[a.pos(off)];
        if (t < 0)
            continue;
        int z = physical(t, map.t.size(), b.orf.reverse) - b.orf.start;
        if (z >= 0 && z % 3 == 0 && z / 3 < int(b.orf.peptide.size()) &&
            map.agrees({a.pos(off, 1), b.pos(z / 3, 1), rev}) &&
            map.agrees({a.pos(off, 2), b.pos(z / 3, 2), rev}) &&
            protein_splice::score_aa(a.orf.peptide[off], b.orf.peptide[z / 3]) > 0)
            return 0;
    }
    if (old_ident > ident || (different == int(removed.size()) && !ident))
        return 0;
    for (int u : removed) {
        map.from[map.to[u]] = -1;
        map.to[u] = -1;
    }
    for (auto p : ps) {
        map.to[p.q] = p.t;
        map.from[p.t] = p.q;
        map.rev[p.q] = p.reverse;
    }
    return 1;
}
inline int exchange_trace(const Orf& oa, const Orf& ob, int x, int y, const Trace& tr,
                          Ledger& map) {
    if (tr.score < 70 || tr.codons.size() < 16)
        return 0;
    CodingAxis a{oa, map.q}, b{ob, map.t};
    int changes = 0;
    for (int k = 3; k + 3 < int(tr.codons.size()); ++k) {
        auto [i, j] = tr.codons[k];
        i += x;
        j += y;
        if (map.agrees({a.pos(i), b.pos(j), oa.reverse != ob.reverse}) &&
            map.agrees({a.pos(i, 1), b.pos(j, 1), oa.reverse != ob.reverse}) &&
            map.agrees({a.pos(i, 2), b.pos(j, 2), oa.reverse != ob.reverse}))
            continue;
        int positive = 0, same = 0, sum = 0;
        for (int p = k - 3; p <= k + 3; ++p) {
            auto [l, r] = tr.codons[p];
            char q = oa.peptide[x + l], t = ob.peptide[y + r];
            int s = protein_splice::score_aa(q, t);
            positive += s > 0;
            same += q == t;
            sum += s;
        }
        if (positive >= 5 && same >= 3 && sum >= 17 &&
            protein_splice::score_aa(oa.peptide[i], ob.peptide[j]) > 0)
            changes += exchange_codon(a, b, i, j, map);
    }
    return changes;
}
