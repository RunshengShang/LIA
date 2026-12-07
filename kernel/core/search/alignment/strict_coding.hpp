#pragma once
#include <alignment/coding_rescue.hpp>
// A translated codon cannot be assembled from three arbitrarily separated
// genome bases. A split is valid only across a canonical intron in the oriented
// target sequence. The evaluator preserves existing pairs.
namespace strict_coding {
struct Evidence {
    int coherent = 0, identical = 0, invalid = 0;
    double score = 0, gap_cost = 0;
    std::set<competitive::Point> supported;
};
inline Evidence evaluate(const std::vector<competitive::Point>& ps, const protein_splice::Job& j,
                         const std::string& q, const std::string& t) {
    const auto& source = j.source_q ? q : t;
    const auto& target = j.source_q ? t : q;
    auto s = j.rev ? competitive::revcomp(source) : source,
         g = j.trev ? competitive::revcomp(target) : target;
    std::map<int, competitive::Point> m;
    Evidence e;
    for (auto p : ps) {
        e.score += competitive::substitution(q[p.q],
                                             p.reverse ? competitive::complement(t[p.t]) : t[p.t]) /
                   100.;
        int x = j.source_q ? p.q : p.t;
        m[j.rev ? int(source.size()) - 1 - x : x] = p;
    }
    for (int x = j.start; x + 3 <= j.end; x += 3) {
        int y[3];
        competitive::Point p[3];
        bool valid = true;
        for (int k = 0; k < 3; ++k) {
            auto it = m.find(x + k);
            if (it == m.end()) {
                valid = false;
                break;
            }
            p[k] = it->second;
            if ((p[k].reverse != j.rev) != j.trev) {
                valid = false;
                break;
            }
            int z = j.source_q ? p[k].t : p[k].q;
            y[k] = j.trev ? int(target.size()) - 1 - z : z;
        }
        if (!valid)
            continue;
        int splits = 0;
        for (int k = 1; k < 3; ++k) {
            int n = y[k] - y[k - 1] - 1;
            if (n == 0)
                continue;
            ++splits;
            if (n < 20 || n > 4096 || g.compare(y[k - 1] + 1, 2, "GT") != 0 ||
                g.compare(y[k] - 2, 2, "AG") != 0)
                valid = false;
        }
        if (!valid || splits > 1) {
            ++e.invalid;
            continue;
        }
        std::string codon;
        for (int k = 0; k < 3; ++k)
            codon += g[y[k]];
        char a = protein_splice::aa(s, x), b = protein_splice::aa(codon, 0);
        if (a == '*' || b == '*' || a == 'X' || b == 'X')
            continue;
        ++e.coherent;
        e.identical += a == b;
        int score = protein_splice::score_aa(a, b);
        e.score += 4 * score;
        if (score > 0)
            for (auto z : p)
                e.supported.insert(z);
    }
    int px = -1, py = -1;
    for (auto [x, p] : m) {
        if (x < j.start || x >= j.end || (p.reverse != j.rev) != j.trev)
            continue;
        int y = j.source_q ? p.t : p.q;
        if (j.trev)
            y = int(target.size()) - 1 - y;
        if (px >= 0) {
            int dx = x - px - 1, dy = y - py - 1;
            auto gap = [](int n) { return n <= 0 ? 0. : 44. + 4 * (n / 3) + (n % 3 ? 68. : 0.); };
            if (dx > 0)
                e.gap_cost += gap(dx);
            if (dy < 0)
                e.gap_cost += 400.;
            else if (dy > 0) {
                bool intron = dy >= 20 && dy <= 4096 && g.compare(py + 1, 2, "GT") == 0 &&
                              g.compare(y - 2, 2, "AG") == 0;
                e.gap_cost += intron ? 116. : gap(dy);
            }
        }
        px = x;
        py = y;
    }
    e.score -= e.gap_cost;
    return e;
}
}  // namespace strict_coding
