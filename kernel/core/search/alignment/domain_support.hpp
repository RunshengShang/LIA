#pragma once
// Inside domain_refine. Independent translated words must include synonymous
// substitutions, so identical flanking DNA cannot certify a coding interior.
inline bool coding_witness(const Orf& a, const Orf& b, int qa, int tb, const Trace& trace,
                           const Ledger& map) {
    int run = 0, words = 0, prev_i = -2, prev_j = -2, syn_bits = 0;
    unsigned letters = 0;
    for (auto [i, j] : trace.codons) {
        i += qa;
        j += tb;
        if (a.peptide[i] != b.peptide[j] || i != prev_i + 1 || j != prev_j + 1) {
            run = 0;
            syn_bits = 0;
            letters = 0;
        }
        prev_i = i;
        prev_j = j;
        if (a.peptide[i] != b.peptide[j])
            continue;
        bool synonymous = false;
        for (int k = 0; k < 3; ++k) {
            Point p{physical(a.start + 3 * i + k, map.q.size(), a.reverse),
                    physical(b.start + 3 * j + k, map.t.size(), b.reverse), a.reverse != b.reverse};
            synonymous |= !map.same(p);
        }
        syn_bits = ((syn_bits << 1) | int(synonymous)) & 15;
        letters |= 1u << (a.peptide[i] - 'A');
        if (++run >= 4 && syn_bits && __builtin_popcount(letters) >= 3) {
            if (++words >= 2)
                return true;
            run = 0;
            letters = 0;
            syn_bits = 0;
        }
    }
    return false;
}
inline bool unclaimed_span(const std::vector<int>& partners, const Orf& e, int start, int end) {
    int lo = e.start + 3 * start, hi = e.start + 3 * end;
    if (e.reverse) {
        int n = partners.size();
        int prev = lo;
        lo = n - hi;
        hi = n - prev;
    }
    return std::find(partners.begin() + lo, partners.begin() + hi, -1) != partners.begin() + hi;
}
