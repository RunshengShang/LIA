#pragma once
namespace domain_refine {
struct Junction {
    int rank, g, s, gd, sd, phase;
    bool query_intron, upstream;
};
inline char jump_aa(const std::string& seq, int at, bool upstream) {
    if (!upstream)
        return protein_splice::aa(seq, at);
    int a = competitive::base(competitive::complement(seq[at + 2]));
    int b = competitive::base(competitive::complement(seq[at + 1]));
    int c = competitive::base(competitive::complement(seq[at]));
    if (std::min({a, b, c}) < 0)
        return 'X';
    return ns_tab_aa_i2c[ns_tab_codon[a * 16 + b * 4 + c]];
}
inline const std::string& jump_axis(const Ledger& m, bool query, int direction) {
    auto& memo = *protein_splice::OrfMemo::active;
    if (query)
        return direction > 0 ? m.q : memo.qr;
    return direction > 0 ? m.t : memo.tr;
}
inline int splice_jumps(Ledger& map) {
    std::vector<Junction> jobs;
    for (bool query_intron : {false, true}) {
        const auto& gmap = query_intron ? map.to : map.from;
        const auto& smap = query_intron ? map.from : map.to;
        const int ng = gmap.size(), ns = smap.size();
        for (int x = 0; x < ng; ++x) {
            int y = gmap[x];
            if (y < 0)
                continue;
            const bool rev = map.rev[query_intron ? x : y];
            for (int gd : {-1, 1}) {
                int sd = rev ? -gd : gd;
                if (x + gd < 0 || x + gd >= ng || gmap[x + gd] >= 0 || y + sd < 0 || y + sd >= ns ||
                    smap[y + sd] >= 0)
                    continue;
                int g = physical(x, ng, gd < 0), s = physical(y, ns, sd < 0);
                if (g < 30 || s < 30 || g + 40 >= ng || s + 30 >= ns)
                    continue;
                const auto& ga = jump_axis(map, query_intron, gd);
                const auto& sa = jump_axis(map, !query_intron, sd);
                for (int d = -4; d <= 4; ++d) {
                    int cut = g + 1 + d, other = s + 1 + d;
                    for (bool upstream : {false, true}) {
                        if (ga.compare(cut, 2, upstream ? "CT" : "GT") != 0)
                            continue;
                        for (int phase = 0; phase < 3; ++phase) {
                            int identical = 0, syn = 0, score = 0;
                            unsigned letters = 0;
                            for (int k = 1; k <= 7; ++k) {
                                int u = cut + phase - 3 * k, v = other + phase - 3 * k;
                                if (u + 2 > g)
                                    continue;
                                char a = jump_aa(ga, u, upstream), b = jump_aa(sa, v, upstream);
                                if (a == 'X' || b == 'X' || a == '*' || b == '*')
                                    break;
                                if (gmap[physical(u, ng, gd < 0)] != physical(v, ns, sd < 0))
                                    break;
                                score += protein_splice::score_aa(a, b);
                                if (a == b) {
                                    ++identical;
                                    letters |= 1u << (a - 'A');
                                    syn += ga.compare(u, 3, sa, v, 3) != 0;
                                }
                            }
                            if (identical >= 4 && syn >= 1 && score >= 19 &&
                                __builtin_popcount(letters) >= 3)
                                jobs.push_back({score + 3 * syn, cut, other, gd, sd, phase,
                                                query_intron, upstream});
                        }
                    }
                }
            }
        }
    }
    std::stable_sort(jobs.begin(), jobs.end(),
                     [](const Junction& a, const Junction& b) { return a.rank > b.rank; });
    int budget = 300000, gain = 0;
    for (const auto& z : jobs) {
        const auto& ga = jump_axis(map, z.query_intron, z.gd);
        const auto& sa = jump_axis(map, !z.query_intron, z.sd);
        const auto& gm = z.query_intron ? map.to : map.from;
        const auto& sm = z.query_intron ? map.from : map.to;
        int ng = ga.size(), ns = sa.size(), s = z.s + z.phase;
        std::array<char, 32> peptide;
        int len = 0;
        while (len < 32 && s + 3 * len + 2 < ns) {
            int v = s + 3 * len;
            if (sm[physical(v, ns, z.sd < 0)] >= 0 || sm[physical(v + 1, ns, z.sd < 0)] >= 0 ||
                sm[physical(v + 2, ns, z.sd < 0)] >= 0)
                break;
            char aa = jump_aa(sa, v, z.upstream);
            if (aa == 'X' || aa == '*')
                break;
            peptide[len++] = aa;
        }
        if (len < 6)
            continue;
        int best = 0, second = 0, where = -1, extent = 0;
        int limit = std::min(ng - 20, z.g + 14000);
        for (auto pos = ga.find(z.upstream ? "AC" : "AG", z.g + 36);
             pos != std::string::npos && int(pos) < limit;
             pos = ga.find(z.upstream ? "AC" : "AG", pos + 1)) {
            int start = int(pos) + 2 + z.phase;
            if (gm[physical(start, ng, z.gd < 0)] >= 0)
                continue;
            int score = 0, peak = 0, stop = 0, ident = 0, syn = 0;
            unsigned letters = 0;
            for (int k = 0; k < len && start + 3 * k + 2 < ng; ++k) {
                int u = start + 3 * k;
                if (gm[physical(u, ng, z.gd < 0)] >= 0 || gm[physical(u + 1, ng, z.gd < 0)] >= 0 ||
                    gm[physical(u + 2, ng, z.gd < 0)] >= 0)
                    break;
                char aa = jump_aa(ga, u, z.upstream);
                if (aa == 'X' || aa == '*')
                    break;
                score += protein_splice::score_aa(aa, peptide[k]);
                --budget;
                if (aa == peptide[k]) {
                    ++ident;
                    letters |= 1u << (aa - 'A');
                    syn += ga.compare(u, 3, sa, s + 3 * k, 3) != 0;
                }
                if (k >= 5 && score > peak && ident >= 4 && syn &&
                    __builtin_popcount(letters) >= 3) {
                    peak = score;
                    stop = k + 1;
                }
                if (score < peak - 9 || budget <= 0)
                    break;
            }
            if (peak > best) {
                second = best;
                best = peak;
                where = start;
                extent = stop;
            } else
                second = std::max(second, peak);
            if (budget <= 0)
                break;
        }
        // A partial competitor scan cannot establish a unique splice site.
        if (budget <= 0)
            break;
        if (best < 30 || best - second < 9)
            continue;
        std::vector<Point> proposal;
        for (int i = 0; i < 3 * extent; ++i) {
            int gpos = physical(where + i, ng, z.gd < 0), spos = physical(s + i, ns, z.sd < 0);
            proposal.push_back(z.query_intron ? Point{gpos, spos, z.gd != z.sd}
                                              : Point{spos, gpos, z.gd != z.sd});
        }
        gain += map.add(proposal);
    }
    return gain;
}
}  // namespace domain_refine
