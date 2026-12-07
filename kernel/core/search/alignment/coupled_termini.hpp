// Use DNA outside the putative coding sequence to corroborate a terminal
// codon before aligning its divergent interior against an established frame.
inline int coupled_termini(const std::vector<Pair>& jobs, const std::vector<Orf>& orfs,
                           Ledger& map) {
    auto* memo = protein_splice::OrfMemo::active;
    struct End {
        int q, t, x, y, m, n, dir, merit;
    };
    std::vector<End> candidates;
    for (const auto& job : jobs) {
        const auto& s = job.support;
        if (s.count < 12 || s.syn < 3)
            continue;
        const auto& a = orfs[job.q];
        const auto& b = orfs[job.t];
        const auto& q = a.reverse ? memo->qr : map.q;
        const auto& t = b.reverse ? memo->tr : map.t;
        for (int dir : {-1, 1}) {
            int x = dir < 0 ? s.first_q : s.last_q, y = dir < 0 ? s.first_t : s.last_t;
            auto ends = [&](const Orf& o, const auto& dna, int edge) {
                std::vector<int> out;
                for (int k = 3; k <= 240; ++k) {
                    int i = edge + dir * k, p = o.start + 3 * i;
                    if (p < 18 || p + 20 >= int(dna.size()) || i < 0 || i > int(o.peptide.size()))
                        break;
                    if (dir > 0 && i == int(o.peptide.size()) && protein_splice::aa(dna, p) == '*')
                        out.push_back(k);
                    if (dir < 0 && i < int(o.peptide.size()) && o.peptide[i] == 'M' &&
                        (dna[p - 3] == 'A' || dna[p - 3] == 'G' || dna[p + 3] == 'G'))
                        out.push_back(k);
                }
                return out;
            };
            auto ls = ends(a, q, x), rs = ends(b, t, y);
            int best = -1, runner = -1, m = 0, n = 0;
            for (int u : ls)
                for (int v : rs) {
                    if (std::max(u, v) > 3 * std::min(u, v) + 8)
                        continue;
                    int l = a.start + 3 * (x + dir * u), r = b.start + 3 * (y + dir * v);
                    int supported = 0, identity = 0, valid = 0;
                    for (int k = 1; k <= 16; ++k) {
                        int off = dir < 0 ? -k : 2 + k;
                        int px = physical(l + off, q.size(), a.reverse),
                            py = physical(r + off, t.size(), b.reverse);
                        supported += map.agrees({px, py, a.reverse != b.reverse});
                        if (competitive::base(q[l + off]) < 0 || competitive::base(t[r + off]) < 0)
                            continue;
                        ++valid;
                        identity += q[l + off] == t[r + off];
                    }
                    if (valid < 12 || (identity < 11 && supported < 8))
                        continue;
                    int score = 2 * identity + supported - std::abs(u - v) / 12;
                    if (score > best) {
                        runner = best;
                        best = score;
                        m = u;
                        n = v;
                    } else
                        runner = std::max(runner, score);
                }
            if (best < 0 || best - runner < 3)
                continue;
            auto vacancies = [&](const Orf& o, int edge, int length, const auto& axis) {
                int n = 0;
                for (int k = 1; k <= length; ++k)
                    n +=
                        axis[physical(o.start + 3 * (edge + dir * k) + 1, axis.size(), o.reverse)] <
                        0;
                return n;
            };
            int room = std::min(vacancies(a, x, m, map.to), vacancies(b, y, n, map.from));
            if (room >= 2)
                candidates.push_back({job.q, job.t, x, y, m, n, dir, best + std::min(45, room)});
        }
    }
    std::stable_sort(candidates.begin(), candidates.end(),
                     [](auto a, auto b) { return a.merit > b.merit; });
    int budget = 600000, gain = 0;
    for (auto e : candidates) {
        int cost = e.m * e.n;
        if (cost > budget)
            continue;
        budget -= cost;
        const auto& a = orfs[e.q];
        const auto& b = orfs[e.t];
        int w = e.n + 1;
        std::vector<int> row(w), prev(w);
        std::vector<unsigned char> trace((e.m + 1) * w);
        for (int j = 0; j < w; ++j)
            prev[j] = -5 * j;
        auto residue = [&](const Orf& o, int k) {
            return k == int(o.peptide.size()) ? '*' : o.peptide[k];
        };
        for (int i = 1; i <= e.m; ++i) {
            row[0] = -5 * i;
            for (int j = 1; j <= e.n; ++j) {
                char aa = residue(a, e.x + e.dir * i), bb = residue(b, e.y + e.dir * j);
                int sub = aa == '*' || bb == '*' ? (aa == bb ? 8 : -12)
                                                 : protein_splice::score_aa(aa, bb);
                int pair = prev[j - 1] + sub + 1, up = prev[j] - 5, left = row[j - 1] - 5;
                row[j] = std::max({pair, up, left});
                trace[i * w + j] = row[j] == pair ? 1 : row[j] == up ? 2 : 3;
            }
            row.swap(prev);
        }
        int i = e.m, j = e.n, match = 0, good = 0, pairs = 0;
        unsigned letters = 0;
        if (trace[i * w + j] != 1)
            continue;
        std::vector<Point> free;
        while (i && j) {
            int op = trace[i * w + j];
            if (op == 2) {
                --i;
                continue;
            }
            if (op == 3) {
                --j;
                continue;
            }
            int u = e.x + e.dir * i, v = e.y + e.dir * j;
            char aa = residue(a, u), bb = residue(b, v);
            if (aa != '*' && bb != '*') {
                ++pairs;
                good += protein_splice::score_aa(aa, bb) > 0;
                if (aa == bb && aa >= 'A' && aa <= 'Z' && aa != 'X') {
                    ++match;
                    letters |= 1u << (aa - 'A');
                }
            }
            for (int k = 0; k < 3; ++k) {
                Point p{physical(a.start + 3 * u + k, map.q.size(), a.reverse),
                        physical(b.start + 3 * v + k, map.t.size(), b.reverse),
                        a.reverse != b.reverse};
                if (map.to[p.q] < 0 && map.from[p.t] < 0)
                    free.push_back(p);
            }
            --i;
            --j;
        }
        if (match >= 3 && __builtin_popcount(letters) >= 3 && 3 * good >= pairs && prev[e.n] > 0)
            gain += map.add(free);
    }
    return gain;
}
