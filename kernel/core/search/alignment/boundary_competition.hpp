#pragma once
namespace domain_refine {
struct BoundarySite {
    int offset, kind, strength;
};
inline std::vector<BoundarySite> boundary_sites(const Orf& o, int edge, int dir,
                                                const Ledger& map) {
    const auto& seq = o.source_q ? map.q : map.t;
    const auto& axis = o.source_q ? map.to : map.from;
    auto nt = [&](int k) {
        char c = seq[physical(k, seq.size(), o.reverse)];
        return o.reverse ? competitive::complement(c) : c;
    };
    std::vector<BoundarySite> out;
    int free = 0;
    int limit = std::min(170, dir < 0 ? edge : int(o.peptide.size()) - edge - 1);
    for (int k = 1; k <= limit; ++k) {
        int i = edge + dir * k, p = o.start + 3 * i;
        free += axis[physical(p + 1, seq.size(), o.reverse)] < 0;
        if (free < 3 || k < 6 || p < 12 || p + 12 >= int(seq.size()))
            continue;
        if (dir < 0 && o.peptide[i] == 'M') {
            int strength = (nt(p - 3) == 'A' || nt(p - 3) == 'G') + (nt(p + 3) == 'G');
            if (strength)
                out.push_back({k, 4, strength + 4});
        }
        if (dir > 0 && i + 1 == int(o.peptide.size())) {
            int stop = lia_synonymous::codon(nt(p + 3), nt(p + 4), nt(p + 5));
            if (stop >= 0 && lia_synonymous::table().aa[stop] == '*')
                out.push_back({k, 5, 6});
        }
        for (int phase = 0; phase < 3; ++phase) {
            int cut = dir < 0 ? p - phase : p + 3 + phase;
            if (dir < 0 && nt(cut - 2) == 'A' && nt(cut - 1) == 'G') {
                int pyr = 0;
                for (int h = 3; h <= 9; ++h)
                    pyr += nt(cut - h) == 'T' || nt(cut - h) == 'C';
                if (pyr >= 5)
                    out.push_back({k, phase, pyr});
            }
            if (dir > 0 && nt(cut) == 'G' && nt(cut + 1) == 'T') {
                int strength = (nt(cut - 1) == 'G') + (nt(cut - 2) == 'A') +
                               (nt(cut + 2) == 'A' || nt(cut + 2) == 'G') + (nt(cut + 3) == 'A') +
                               2 * (nt(cut + 4) == 'G') + (nt(cut + 5) == 'T');
                if (strength >= 4)
                    out.push_back({k, phase, strength});
            }
        }
    }
    return out;
}
inline int boundary_competition(const Orf& a, const Orf& b, int x, int y, int dir, Ledger& map,
                                int& budget) {
    if (budget < 120)
        return 0;
    auto left = boundary_sites(a, x, dir, map);
    if (left.empty())
        return 0;
    auto right = boundary_sites(b, y, dir, map);
    if (right.empty())
        return 0;
    struct End {
        int m, n, rank;
    };
    std::vector<End> options;
    for (auto u : left)
        for (auto v : right) {
            if (u.kind != v.kind || std::max(u.offset, v.offset) > 3 * std::min(u.offset, v.offset))
                continue;
            int signal = 0, positive = 0;
            for (int k = 0; k < std::min({8, u.offset, v.offset}); ++k) {
                int i = x + dir * (u.offset - k), j = y + dir * (v.offset - k);
                int sub = protein_splice::score_aa(a.peptide[i], b.peptide[j]);
                signal += sub;
                positive += sub > 0;
            }
            if (positive < 3 || signal < 3)
                continue;
            options.push_back(
                {u.offset, v.offset,
                 signal + u.strength + v.strength - std::abs(u.offset - v.offset) / 9});
        }
    std::stable_sort(options.begin(), options.end(),
                     [](auto a, auto b) { return a.rank > b.rank; });
    int trials = 0;
    for (auto end : options) {
        int m = end.m, n = end.n;
        if (3 * m * n > budget || trials >= 3)
            continue;
        ++trials;
        budget -= 3 * m * n;
        std::string q, t;
        for (int i = 1; i <= m; ++i)
            q += a.peptide[x + dir * i];
        for (int j = 1; j <= n; ++j)
            t += b.peptide[y + dir * j];
        auto evaluate = [&](const std::string& other, std::vector<unsigned char>* path) {
            int width = n + 1;
            std::vector<int> prev(width), row(width);
            for (int j = 0; j <= n; ++j)
                prev[j] = -4 * j;
            for (int i = 1; i <= m; ++i) {
                row[0] = -4 * i;
                for (int j = 1; j <= n; ++j) {
                    int diag = prev[j - 1] + protein_splice::score_aa(q[i - 1], other[j - 1]) + 1;
                    row[j] = std::max({diag, prev[j] - 4, row[j - 1] - 4});
                    if (path)
                        (*path)[i * width + j] = row[j] == diag ? 1 : row[j] == prev[j] - 4 ? 2 : 3;
                }
                prev.swap(row);
            }
            return prev[n];
        };
        std::vector<unsigned char> trace((m + 1) * (n + 1));
        int observed = evaluate(t, &trace);
        std::string reversed(t.rbegin(), t.rend()), rotated = t.substr(n / 2) + t.substr(0, n / 2);
        if (observed < std::max(evaluate(reversed, nullptr), evaluate(rotated, nullptr)) + 5 +
                           std::min(m, n) / 12)
            continue;
        int i = m, j = n, positive = 0, syn = 0;
        unsigned letters = 0;
        std::vector<Point> points;
        while (i && j) {
            int op = trace[i * (n + 1) + j];
            if (op == 2) {
                --i;
                continue;
            }
            if (op == 3) {
                --j;
                continue;
            }
            int u = x + dir * i, v = y + dir * j;
            bool changed = false;
            positive += protein_splice::score_aa(q[i - 1], t[j - 1]) > 0;
            for (int k = 0; k < 3; ++k) {
                Point p{physical(a.start + 3 * u + k, map.q.size(), a.reverse),
                        physical(b.start + 3 * v + k, map.t.size(), b.reverse),
                        a.reverse != b.reverse};
                changed |= !map.same(p);
                if (map.to[p.q] < 0 && map.from[p.t] < 0)
                    points.push_back(p);
            }
            if (q[i - 1] == t[j - 1]) {
                letters |= 1u << (q[i - 1] - 'A');
                syn += changed;
            }
            --i;
            --j;
        }
        if (positive < 5 || syn < 2 || __builtin_popcount(letters) < 4 || points.size() < 6)
            continue;
        return map.add(points);
    }
    return 0;
}
}  // namespace domain_refine
