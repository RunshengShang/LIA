// Anchor a DNA-derived protein tail at one end and require a matching start
// or stop codon at the other. Genomic introns may separate several exons.
namespace domain_refine {
inline thread_local const std::vector<std::pair<int, int>>* exon_witness = nullptr;
struct ExonScope {
    const std::vector<std::pair<int, int>>* previous = exon_witness;
    explicit ExonScope(const std::vector<std::pair<int, int>>& keys) {
        exon_witness = &keys;
    }
    ~ExonScope() {
        exon_witness = previous;
    }
};
struct TerminalThread {
    bool source_q, source_rev, target_rev;
    int dir, first_source, first_target, genomic_length, rank;
    std::string peptide;
    bool internal = false;
};

inline int thread_terminal(const TerminalThread& job, Ledger& map, int& budget) {
    const auto* memo = protein_splice::OrfMemo::active;
    const auto& source = job.source_q ? map.q : map.t;
    const auto& target = job.source_q ? map.t : map.q;
    const auto& seq = job.target_rev ? (job.source_q ? memo->tr : memo->qr) : target;
    const int dir = job.dir, n = job.genomic_length, m = job.peptide.size(), w = n + 1;
    if (2LL * m * n > budget || n < 30 || m < 9)
        return 0;
    budget -= 2 * m * n;
    auto nt = [&](int k) { return seq[job.first_target + dir * k]; };
    std::vector<char> residues(w, 'X');
    std::vector<unsigned char> donor(w), acceptor(w), terminal(w);
    for (int j = 0; j <= n; ++j) {
        if (j >= 3) {
            int p = job.first_target + dir * (j - 3) - (dir < 0 ? 2 : 0);
            residues[j] = protein_splice::aa(seq, p);
            terminal[j] = dir > 0 ? residues[j] == '*' : residues[j] == 'M';
        }
        donor[j] = j + 1 < n && (dir > 0 ? (nt(j) == 'G' && nt(j + 1) == 'T')
                                         : (nt(j) == 'G' && nt(j + 1) == 'A'));
        acceptor[j] = j >= 2 && (dir > 0 ? (nt(j - 2) == 'A' && nt(j - 1) == 'G')
                                         : (nt(j - 2) == 'T' && nt(j - 1) == 'G'));
    }
    // A split codon has at most sixteen distinct prefixes. Retain the
    // best donor per prefix, then combine it with the actual acceptor bases.
    std::array<std::vector<int>, 3> prefix, suffix;
    for (int ph : {1, 2}) {
        prefix[ph].assign(w, -1);
        suffix[ph].assign(w, -1);
        for (int end = 0; end <= n; ++end) {
            if (end >= ph) {
                int code = 0;
                for (int k = end - ph; k < end; ++k) {
                    int b = competitive::base(nt(k));
                    if (b < 0) {
                        code = -1;
                        break;
                    }
                    code = 4 * code + b;
                }
                prefix[ph][end] = code;
            }
            if (end >= 3 - ph) {
                int code = 0;
                for (int k = end - (3 - ph); k < end; ++k) {
                    int b = competitive::base(nt(k));
                    if (b < 0) {
                        code = -1;
                        break;
                    }
                    code = 4 * code + b;
                }
                suffix[ph][end] = code;
            }
        }
    }
    std::array<int, 64> codon_aa{};
    for (int k = 0; k < 64; ++k) {
        int id = dir > 0 ? k : ((k & 3) * 16 + (k & 12) + k / 16);
        codon_aa[k] = ns_tab_codon[id];
    }
    constexpr int low = -20000;
    std::vector<uint16_t> trace((m + 1) * w);
    std::vector<uint8_t> ext_bits((m + 1) * w);
    auto solve = [&](const std::string& protein, bool record) {
        std::vector<int> prev(w, low), row(w, low), vert(w, low);
        prev[0] = 0;
        int best = low, end = 0;
        for (int j = 1; j <= n; ++j) {
            if (j >= 30 && donor[0] && acceptor[j]) {
                prev[j] = -13;
                if (record)
                    trace[j] = static_cast<uint16_t>((j << 3) | 4);
            } else if (j % 3 == 0 && j <= 15) {
                prev[j] = -9 - j / 3;
                if (record)
                    trace[j] = 3;
            }
        }
        for (int i = 1; i <= m; ++i) {
            row[0] = -9 - i;
            if (record)
                trace[i * w] = 2;
            int splice = low, origin = 0, horizontal[3] = {low, low, low};
            int val[3][16], at[3][16]{};
            for (auto& v : val)
                std::fill(v, v + 16, low);
            char aa = protein[i - 1];
            const auto* sc = ns_mat_blosum62 + 22 * ns_tab_aa20[(unsigned char)aa];
            for (int j = 1; j <= n; ++j) {
                int s = low;
                unsigned op = 0;
                if (j >= 3) {
                    char b = residues[j];
                    int sub =
                        (aa == '*' || b == '*')
                            ? (aa == b ? 7 : -16)
                            : (aa == 'X' || b == 'X' ? -2 : sc[ns_tab_aa20[(unsigned char)b]] + 1);
                    s = prev[j - 3] + sub;
                    op = 1;
                }
                bool ve = vert[j] - 1 > prev[j] - 10;
                vert[j] = ve ? vert[j] - 1 : prev[j] - 10;
                if (vert[j] > s) {
                    s = vert[j];
                    op = 2;
                }
                auto& h = horizontal[j % 3];
                bool he = j >= 3 && h - 1 > row[j - 3] - 10;
                h = j < 3 ? low : (he ? h - 1 : row[j - 3] - 10);
                if (h > s) {
                    s = h;
                    op = 3;
                }
                if (j >= 30 && donor[j - 30] && row[j - 30] > splice) {
                    splice = row[j - 30];
                    origin = j - 30;
                }
                int jump = 0;
                if (acceptor[j] && splice - 13 > s) {
                    s = splice - 13;
                    op = 4;
                    jump = j - origin;
                }
                for (int ph : {1, 2}) {
                    int accept = j - (3 - ph), d = accept - 30;
                    if (d >= ph && donor[d] && prefix[ph][d] >= 0) {
                        int u = prefix[ph][d];
                        if (prev[d - ph] > val[ph][u]) {
                            val[ph][u] = prev[d - ph];
                            at[ph][u] = d - ph;
                        }
                    }
                    if (accept < 2 || !acceptor[accept] || suffix[ph][j] < 0)
                        continue;
                    int shift = 2 * (3 - ph);
                    for (int u = 0; u < (1 << (2 * ph)); ++u) {
                        int aa_id = codon_aa[(u << shift) | suffix[ph][j]];
                        char b = ns_tab_aa_i2c[aa_id];
                        if (b == '*' || aa == '*')
                            continue;
                        int score = val[ph][u] - 14 + sc[aa_id] + 1;
                        if (score > s) {
                            s = score;
                            op = 4 + ph;
                            jump = j - at[ph][u];
                        }
                    }
                }
                row[j] = s;
                // Store affine predecessor decisions independently of the
                // chosen main state. Splice lengths are needed only for op 4.
                if (record)
                    trace[i * w + j] = op >= 4 ? uint16_t((jump << 3) | op) : uint16_t(op);
                if (record) {
                    const int idx = i * w + j;
                    ext_bits[idx] = uint8_t(ve | (he << 1));
                }
                if (i == m && j == n && (job.internal || terminal[j]) && op == 1 && s > best) {
                    best = s;
                    end = j;
                }
            }
            prev.swap(row);
        }
        return std::pair<int, int>{best, end};
    };
    auto result = solve(job.peptide, true);
    if (result.second == 0 || result.first < 12)
        return 0;
    std::string control = job.peptide;
    std::reverse(control.begin(), control.end() - 1);
    if (result.first < solve(control, false).first + 7 + m / 30)
        return 0;
    int i = m, j = result.second, state = 0, paired = 0, matches = 0, positive = 0, splices = 0;
    unsigned letters = 0;
    std::vector<Point> novel;
    while (i || j) {
        int index = i * w + j, mark = trace[index], op = state ? state : (mark & 7);
        if (op == 4) {
            j -= mark >> 3;
            ++splices;
            state = 0;
            continue;
        }
        if ((op == 5 || op == 6) && i) {
            int ph = op - 4, from = j - (mark >> 3), accept = j - (3 - ph);
            if (from < 0 || accept < from + ph || j > n)
                return 0;
            int k0 = prefix[ph][from + ph], k1 = suffix[ph][j];
            if (k0 < 0 || k1 < 0)
                return 0;
            char aa = job.peptide[i - 1], b = ns_tab_aa_i2c[codon_aa[(k0 << (2 * (3 - ph))) | k1]];
            if (aa != 'X' && b != 'X') {
                ++paired;
                positive += protein_splice::score_aa(aa, b) > 0;
                if (aa == b && aa >= 'A' && aa <= 'Z') {
                    ++matches;
                    letters |= 1u << (aa - 'A');
                }
                for (int k = 0; k < 3; ++k) {
                    int u = physical(job.first_source + dir * (3 * (i - 1) + k), source.size(),
                                     job.source_rev);
                    int off = k < ph ? from + k : accept + k - ph;
                    int vv = physical(job.first_target + dir * off, target.size(), job.target_rev);
                    Point p{job.source_q ? u : vv, job.source_q ? vv : u,
                            job.source_rev != job.target_rev};
                    if (map.to[p.q] < 0 && map.from[p.t] < 0)
                        novel.push_back(p);
                }
            }
            --i;
            j = from;
            state = 0;
            ++splices;
            continue;
        }
        if (op == 2 && i) {
            --i;
            state = ext_bits[index] & 1 ? 2 : 0;
            continue;
        }
        if (op == 3 && j >= 3) {
            j -= 3;
            state = ext_bits[index] & 2 ? 3 : 0;
            continue;
        }
        if (op != 1 || !i || j < 3)
            return 0;
        char aa = job.peptide[i - 1], b = residues[j];
        if (aa != 'X' && b != 'X' && (aa != '*' || b == '*')) {
            ++paired;
            positive += aa == b || protein_splice::score_aa(aa, b) > 0;
            if (aa == b && aa >= 'A' && aa <= 'Z') {
                ++matches;
                letters |= 1u << (aa - 'A');
            }
            for (int k = 0; k < 3; ++k) {
                int u = physical(job.first_source + dir * (3 * (i - 1) + k), source.size(),
                                 job.source_rev);
                int v =
                    physical(job.first_target + dir * (j - 3 + k), target.size(), job.target_rev);
                Point p{job.source_q ? u : v, job.source_q ? v : u,
                        job.source_rev != job.target_rev};
                if (map.to[p.q] < 0 && map.from[p.t] < 0)
                    novel.push_back(p);
            }
        }
        --i;
        j -= 3;
        state = 0;
    }
    if (!splices || matches < 4 || __builtin_popcount(letters) < 3 || 3 * positive < paired ||
        novel.size() < 9)
        return 0;
    return map.add(novel);
}

inline int spliced_terminal_paths(const std::vector<Pair>& jobs, const std::vector<Orf>& entries,
                                  Ledger& map) {
    const auto* memo = protein_splice::OrfMemo::active;
    std::vector<TerminalThread> proposals;
    if (!exon_witness)
        return 0;
    for (const auto& j : jobs) {
        if (!std::binary_search(exon_witness->begin(), exon_witness->end(),
                                std::make_pair(j.q, j.t)))
            continue;
        const auto& s = j.support;
        if (s.syn < 2 || s.count < 10)
            continue;
        for (bool source_q : {true, false})
            for (int dir : {-1, 1}) {
                const auto& a = entries[source_q ? j.q : j.t];
                const auto& b = entries[source_q ? j.t : j.q];
                int ai =
                    source_q ? (dir > 0 ? s.last_q : s.first_q) : (dir > 0 ? s.last_t : s.first_t);
                int bi =
                    source_q ? (dir > 0 ? s.last_t : s.first_t) : (dir > 0 ? s.last_q : s.first_q);
                const auto& source = source_q ? map.q : map.t;
                const auto& target = source_q ? map.t : map.q;
                const auto& seq = a.reverse ? (source_q ? memo->qr : memo->tr) : source;
                const auto& axis = source_q ? map.to : map.from;
                int p = a.start + 3 * ai + (dir > 0 ? 3 : -1),
                    t = b.start + 3 * bi + (dir > 0 ? 3 : -1);
                std::string protein;
                int free = 0, valid = 0, initiators = 0;
                for (int k = 0; k < 320; ++k) {
                    int u = p + dir * 3 * k, lo = dir < 0 ? u - 2 : u;
                    if (lo < 0 || lo + 3 > int(seq.size()))
                        break;
                    char aa = protein_splice::aa(seq, lo);
                    protein += aa;
                    if (aa != 'X') {
                        ++valid;
                        free += axis[physical(lo + 1, source.size(), a.reverse)] < 0;
                    }
                    if (dir < 0 && aa == '*')
                        break;
                    // A genomic splice motif can bound an internal exon. Limit
                    // nominations to a changed occupancy boundary and sparse lengths.
                    int end = u + 2 * dir, after = end + dir;
                    bool splice_site = after >= 1 && after + 1 < int(seq.size()) &&
                                       (dir > 0 ? seq[after] == 'G' && seq[after + 1] == 'T'
                                                : seq[after] == 'G' && seq[after - 1] == 'A');
                    if (splice_site && (k >= 14 && k <= 170) && valid * 4 >= 3 * (k + 1) &&
                        free * 2 >= k && s.syn >= 3 && s.count >= 12 && aa != '*' && aa != 'X') {
                        int limit = std::min({5200, 1200 + int(protein.size()) * 15,
                                              dir > 0 ? int(target.size()) - t : t + 1});
                        if (limit >= 90 && t >= 0 && t < int(target.size()))
                            proposals.push_back({source_q, a.reverse, b.reverse, dir, p, t, limit,
                                                 4 * std::min(free, 100) + std::min(s.syn, 16),
                                                 protein, true});
                    }
                    if ((dir > 0 && aa == '*') ||
                        (dir < 0 && aa == 'M' && lo >= 3 &&
                         (seq[lo - 3] == 'A' || seq[lo - 3] == 'G') && ++initiators <= 3)) {
                        int limit = std::min({6500, 2000 + int(protein.size()) * 12,
                                              dir > 0 ? int(target.size()) - t : t + 1});
                        if (free >= 7 && valid >= 12 && limit >= 90 && t >= 0 &&
                            t < int(target.size()))
                            proposals.push_back({source_q, a.reverse, b.reverse, dir, p, t, limit,
                                                 5 * std::min(free, 100) + std::min(s.syn, 16) +
                                                     10 * free / (k + 1),
                                                 protein});
                        if (dir > 0)
                            break;
                    }
                }
            }
    }
    // Nominate the distal end separately from the initiating anchor. A
    // stop or AUG by itself is too frequent to justify a genomic DP.
    std::set<std::tuple<bool, bool, bool, int, int, int, int>> seen;
    std::vector<TerminalThread> located;
    for (auto& p : proposals) {
        if (!seen.emplace(p.source_q, p.source_rev, p.target_rev, p.dir, p.first_source,
                          p.first_target, int(p.peptide.size()))
                 .second)
            continue;
        const auto& source = p.source_q ? map.q : map.t;
        const auto& target = p.source_q ? map.t : map.q;
        const auto& axis = p.target_rev ? (p.source_q ? memo->tr : memo->qr) : target;
        const auto& dna = p.source_rev ? (p.source_q ? memo->qr : memo->tr) : source;
        const int m = p.peptide.size(), dir = p.dir;
        const int source_end = p.first_source + dir * (3 * m - 1);
        int best = 0, end = 0;
        for (int j = 27; j <= p.genomic_length; ++j) {
            int edge = p.first_target + dir * (j - 1), codon = std::min(edge, edge - 2 * dir);
            if (protein_splice::aa(axis, codon) != p.peptide.back())
                continue;
            if (p.internal) {
                int u = edge + dir;
                if (u < 1 || u + 1 >= int(axis.size()) ||
                    !(dir > 0 ? axis[u] == 'G' && axis[u + 1] == 'T'
                              : axis[u] == 'G' && axis[u - 1] == 'A'))
                    continue;
            }
            int near = 0, ident = 0, pos = 0, flank = 0;
            for (int k = 1; k <= std::min(10, m - 1) && 3 * k + 3 <= j; ++k) {
                char a = p.peptide[m - 1 - k], b = protein_splice::aa(axis, codon - dir * 3 * k);
                if (a == 'X' || b == 'X' || b == '*')
                    continue;
                int score = protein_splice::score_aa(a, b);
                near += score;
                ident += a == b;
                pos += score > 0;
            }
            for (int k = 1; k <= 12; ++k) {
                int x = source_end + dir * k, y = edge + dir * k;
                if (x < 0 || x >= int(dna.size()) || y < 0 || y >= int(axis.size()))
                    break;
                flank += competitive::base(dna[x]) >= 0 && dna[x] == axis[y];
            }
            if (p.internal && (ident < 3 || pos < 5 || near < 12))
                continue;
            if ((ident < 3 || pos < 5 || near < 10) && flank < 9)
                continue;
            int score = near + 3 * flank + 2 * ident;
            if (score > best) {
                best = score;
                end = j;
            }
        }
        if (end) {
            p.genomic_length = end;
            p.rank = best * 12 + std::min(120, p.rank / 4);
            located.push_back(std::move(p));
        }
    }
    proposals.swap(located);
    std::stable_sort(proposals.begin(), proposals.end(),
                     [](const auto& a, const auto& b) { return a.rank > b.rank; });
    int budget = 1900000, internal_budget = 560000, gain = 0;
    for (const auto& p : proposals)
        gain += thread_terminal(p, map, p.internal ? internal_budget : budget);
    return gain;
}
}  // namespace domain_refine
