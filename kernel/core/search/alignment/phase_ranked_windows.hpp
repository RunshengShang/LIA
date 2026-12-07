#pragma once
namespace domain_refine {
struct PhaseWindow {
    int q, t, x, y, m, n, rank;
    bool terminal;
};

inline int aligned_residue(const Orf& a, const Orf& b, int i, const Ledger& map) {
    int x = physical(a.start + 3 * i, map.q.size(), a.reverse), t = map.to[x];
    if (t < 0 || map.rev[x] != (a.reverse != b.reverse))
        return -1;
    int offset = physical(t, map.t.size(), b.reverse) - b.start;
    if (offset < 0 || offset % 3 || offset / 3 >= int(b.peptide.size()))
        return -1;
    for (int k = 1; k <= 2; ++k) {
        int px = x + (a.reverse ? -k : k), py = t + (b.reverse ? -k : k);
        if (map.to[px] != py || map.rev[px] != map.rev[x])
            return -1;
    }
    return offset / 3;
}

inline void phase_window(const Orf& a, const Orf& b, PhaseWindow w, const Ledger& map,
                         std::vector<PhaseWindow>& out) {
    if (w.m < 1 || w.n < 1 || std::max(w.m, w.n) > 200 ||
        std::max(w.m, w.n) > 4 * std::min(w.m, w.n) + 8)
        return;
    auto available = [](const Orf& o, int start, int count, const auto& axis) {
        int total = 0;
        for (int i = start; i < start + count; ++i)
            for (int k = 0; k < 3; ++k)
                total += axis[physical(o.start + 3 * i + k, axis.size(), o.reverse)] < 0;
        return total;
    };
    int room = std::min(available(a, w.x, w.m, map.to), available(b, w.y, w.n, map.from));
    if (room < 2)
        return;
    w.rank += 300 * room / (3 * std::max(w.m, w.n) + 8);
    out.push_back(w);
}

// Global codon path between two anchors with a small prior for existing
// coordinates. Compare traceback edges with the ledger before committing.
inline int phase_trace(const Orf& a, const Orf& b, const PhaseWindow& p, Ledger& map) {
    int stride = p.n + 1;
    std::vector<int> prev(stride), row(stride);
    std::vector<unsigned char> trace((p.m + 1) * stride);
    for (int j = 0; j <= p.n; ++j)
        prev[j] = -5 * j;
    for (int i = 1; i <= p.m; ++i) {
        row[0] = -5 * i;
        for (int j = 1; j <= p.n; ++j) {
            int qi = p.x + i - 1, tj = p.y + j - 1;
            int x = physical(a.start + 3 * qi + 1, map.q.size(), a.reverse);
            int y = physical(b.start + 3 * tj + 1, map.t.size(), b.reverse);
            int pair = prev[j - 1] + protein_splice::score_aa(a.peptide[qi], b.peptide[tj]) + 1 +
                       3 * (map.to[x] == y && map.rev[x] == (a.reverse != b.reverse));
            row[j] = std::max({pair, prev[j] - 5, row[j - 1] - 5});
            trace[i * stride + j] = row[j] == pair ? 1 : row[j] == prev[j] - 5 ? 2 : 3;
        }
        prev.swap(row);
    }
    int i = p.m, j = p.n, same = 0, positive = 0, n = 0;
    std::vector<Point> path;
    while (i && j) {
        int op = trace[i * stride + j];
        if (op == 2) {
            --i;
            continue;
        }
        if (op == 3) {
            --j;
            continue;
        }
        int u = p.x + --i, v = p.y + --j;
        ++n;
        same += a.peptide[u] == b.peptide[v];
        positive += protein_splice::score_aa(a.peptide[u], b.peptide[v]) > 0;
        for (int k = 0; k < 3; ++k)
            path.push_back({physical(a.start + 3 * u + k, map.q.size(), a.reverse),
                            physical(b.start + 3 * v + k, map.t.size(), b.reverse),
                            a.reverse != b.reverse});
    }
    if (!n || (n >= 6 && 5 * positive < n) || (p.terminal && (same < 4 || positive < 7)))
        return 0;
    return map.add(path);
}

inline int phase_ranked_windows(const std::vector<Orf>& entries, const std::vector<Pair>& jobs,
                                Ledger& map) {
    std::vector<PhaseWindow> windows;
    std::vector<std::tuple<int, int, int, int, int>> edges;
    for (const auto& job : jobs) {
        const auto& s = job.support;
        if (s.syn < 2 || s.count < 9)
            continue;
        const auto& a = entries[job.q];
        const auto& b = entries[job.t];
        int first = -1, first_t = -1, last = -1, last_t = -1, prev = -2, run = 0, conserved = 0;
        for (int i = 0; i < int(a.peptide.size()); ++i) {
            int j = aligned_residue(a, b, i, map);
            if (j < 0) {
                run = conserved = 0;
                prev = -2;
                continue;
            }
            if (j != prev + 1) {
                run = conserved = 0;
            }
            ++run;
            prev = j;
            conserved += protein_splice::score_aa(a.peptide[i], b.peptide[j]) > 0;
            if (run > 3)
                conserved -= protein_splice::score_aa(a.peptide[i - 3], b.peptide[j - 3]) > 0;
            if (run < 3 || conserved < 2)
                continue;
            if (first < 0) {
                first = i - 2;
                first_t = j - 2;
            }
            for (int dir : {-1, 1}) {
                int u = dir > 0 ? i : i - 2, v = dir > 0 ? j : j - 2;
                int qi = u + dir, tj = v + dir, qfar = u + 6 * dir, tfar = v + 6 * dir;
                if (qfar < 0 || tfar < 0 || qfar >= int(a.peptide.size()) ||
                    tfar >= int(b.peptide.size()))
                    continue;
                if (map.to[physical(a.start + 3 * qi + 1, map.q.size(), a.reverse)] < 0 &&
                    map.from[physical(b.start + 3 * tj + 1, map.t.size(), b.reverse)] < 0 &&
                    map.to[physical(a.start + 3 * qfar + 1, map.q.size(), a.reverse)] < 0 &&
                    map.from[physical(b.start + 3 * tfar + 1, map.t.size(), b.reverse)] < 0)
                    edges.emplace_back(job.q, job.t, u, v, dir);
            }
            if (last >= 0 && i - 2 > last && j - 2 > last_t)
                phase_window(
                    a, b,
                    {job.q, job.t, last + 1, last_t + 1, i - last - 3, j - last_t - 3, 120, false},
                    map, windows);
            last = i;
            last_t = j;
        }
        if (first < 0 || last < first)
            continue;
        // A paired initiation codon and a conserved interior distinguish a
        // terminal exon from a random ORF. Consider every nearby initiator.
        int mx = -1, my = -1, merit = -100000;
        for (int i = std::max(0, first - 180); i < first; ++i)
            if (a.peptide[i] == 'M')
                for (int j = std::max(0, first_t - 180); j < first_t; ++j)
                    if (b.peptide[j] == 'M') {
                        int score = 0;
                        for (int k = 1; k <= 5 && i + k < first && j + k < first_t; ++k)
                            score += protein_splice::score_aa(a.peptide[i + k], b.peptide[j + k]);
                        score -= std::abs((first - i) - (first_t - j)) / 8;
                        if (score > merit) {
                            mx = i;
                            my = j;
                            merit = score;
                        }
                    }
        if (merit >= 3)
            phase_window(a, b, {job.q, job.t, mx, my, first - mx, first_t - my, merit, true}, map,
                         windows);
    }
    std::stable_sort(windows.begin(), windows.end(),
                     [](auto a, auto b) { return a.rank > b.rank; });
    int cells = 500000, gain = 0;
    for (const auto& w : windows) {
        int cost = w.m * w.n;
        if (cost > cells)
            continue;
        cells -= cost;
        gain += phase_trace(entries[w.q], entries[w.t], w, map);
    }
    int boundary_budget = 280000;
    for (auto [qi, ti, x, y, dir] : edges) {
        if (boundary_budget < 120)
            break;
        gain += boundary_competition(entries[qi], entries[ti], x, y, dir, map, boundary_budget);
    }
    return gain;
}
}  // namespace domain_refine
