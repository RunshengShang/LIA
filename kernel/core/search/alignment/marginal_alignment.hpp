#pragma once
namespace standalone::posterior_coding {
using Orf = domain_refine::Orf;
inline int axis(int x, int n, bool reverse) {
    return reverse ? n - 1 - x : x;
}
struct PairStates {
    double m = 0, x = 0, y = 0;
};
struct Confidence {
    int i, j;
    double probability;
};
// Forward/backward sums over all codon-preserving affine paths between
// two conserved peptide anchors. Bounds on window length keep the ordinary
// (non-log) partition function inside the binary64 range.
inline std::vector<Confidence> expected_pairs(std::string_view a, std::string_view b) {
    const int m = a.size(), n = b.size(), w = n + 1;
    constexpr double open = .047, extend = .57;
    static const auto emission = []() {
        std::array<std::array<double, 26>, 26> tbl{};
        for (int i = 0; i < 26; ++i)
            for (int j = 0; j < 26; ++j)
                tbl[i][j] =
                    std::exp2(.42 * protein_splice::score_aa(char('A' + i), char('A' + j)) + .18);
        return tbl;
    }();
    std::vector<PairStates> f((m + 1) * w), r(f.size());
    f[0].m = 1;
    for (int i = 0; i <= m; ++i)
        for (int j = 0; j <= n; ++j) {
            int k = i * w + j;
            auto& v = f[k];
            if (i && j) {
                auto p = f[k - w - 1];
                v.m = (p.m + p.x + p.y) * emission[a[i - 1] - 'A'][b[j - 1] - 'A'];
            }
            if (i) {
                auto p = f[k - w];
                v.x = open * p.m + extend * p.x;
            }
            if (j) {
                auto p = f[k - 1];
                v.y = open * p.m + extend * p.y;
            }
        }
    auto end = f.back();
    const double total = end.m + end.x + end.y;
    if (!(total > 0 && std::isfinite(total)))
        return {};
    r.back() = {1, 1, 1};
    std::vector<double> weight(f.size()), qx(m + 1, 1), ty(n + 1, 1);
    for (int i = m; i >= 0; --i)
        for (int j = n; j >= 0; --j) {
            int k = i * w + j;
            if (i != m || j != n) {
                double diagonal =
                    i < m && j < n ? emission[a[i] - 'A'][b[j] - 'A'] * r[k + w + 1].m : 0;
                double x = i < m ? r[k + w].x : 0, y = j < n ? r[k + 1].y : 0;
                r[k] = {diagonal + open * (x + y), diagonal + extend * x, diagonal + extend * y};
            }
            if (i && j) {
                weight[k] = std::min(1., f[k].m * r[k].m / total);
                qx[i] -= weight[k];
                ty[j] -= weight[k];
            }
        }
    std::vector<double> dp(f.size());
    std::vector<unsigned char> trace(f.size());
    for (int i = 1; i <= m; ++i)
        for (int j = 1; j <= n; ++j) {
            int k = i * w + j;
            double pair =
                dp[k - w - 1] + 2 * weight[k] - .25 * (std::max(0., qx[i]) + std::max(0., ty[j]));
            dp[k] = std::max({dp[k - w], dp[k - 1], pair});
            trace[k] = dp[k] == pair ? 1 : dp[k] == dp[k - w] ? 2 : 3;
        }
    int i = m, j = n;
    std::vector<Confidence> result;
    while (i && j) {
        int k = i * w + j;
        if (trace[k] == 2) {
            --i;
            continue;
        }
        if (trace[k] == 3) {
            --j;
            continue;
        }
        --i;
        --j;
        if (weight[k] >= .045)
            result.push_back({i, j, weight[k]});
    }
    std::reverse(result.begin(), result.end());
    return result;
}
inline int marginal_window(const Orf& a, const Orf& b, int x, int y, int m, int n,
                           domain_refine::Ledger& map) {
    if (m < 2 || n < 2 || m > 88 || n > 88)
        return 0;
    auto selected = expected_pairs(std::string_view(a.peptide).substr(x, m),
                                   std::string_view(b.peptide).substr(y, n));
    int existing = 0, oldident = 0, previous_frame = 0;
    auto qp = [&](int i) { return axis(a.start + 3 * x + i, map.q.size(), a.reverse); };
    auto tp = [&](int j) { return axis(b.start + 3 * y + j, map.t.size(), b.reverse); };
    int qlo = std::min(qp(0), qp(3 * m - 1)), qhi = std::max(qp(0), qp(3 * m - 1));
    int tlo = std::min(tp(0), tp(3 * n - 1)), thi = std::max(tp(0), tp(3 * n - 1));
    bool reverse = a.reverse != b.reverse;
    for (int i = 0; i < 3 * m; ++i) {
        int h = qp(i), v = map.to[h];
        if (v < 0)
            continue;
        if (v < tlo || v > thi || map.rev[h] != reverse)
            return 0;
        ++existing;
        oldident += map.same({h, v, reverse});
        int off = (axis(v, map.t.size(), b.reverse) - b.start) % 3;
        previous_frame += off == i % 3;
    }
    for (int j = tlo; j <= thi; ++j)
        if (map.from[j] >= 0 && (map.from[j] < qlo || map.from[j] > qhi))
            return 0;
    int count = 3 * int(selected.size()), ident = 0, positive = 0;
    double supported = 0;
    for (auto p : selected) {
        int sub = protein_splice::score_aa(a.peptide[x + p.i], b.peptide[y + p.j]);
        positive += sub > 0;
        supported += p.probability;
        for (int k = 0; k < 3; ++k)
            ident += map.same({qp(3 * p.i + k), tp(3 * p.j + k), reverse});
    }
    if (count < existing || (count == existing && count == previous_frame) ||
        4 * positive < int(selected.size()) || 4 * supported < selected.size() ||
        ident + (count - previous_frame) / 4 < oldident)
        return 0;
    for (int i = qlo; i <= qhi; ++i)
        if (map.to[i] >= 0) {
            map.from[map.to[i]] = -1;
            map.to[i] = -1;
        }
    for (auto p : selected)
        for (int k = 0; k < 3; ++k) {
            int h = qp(3 * p.i + k), v = tp(3 * p.j + k);
            map.to[h] = v;
            map.from[v] = h;
            map.rev[h] = reverse;
        }
    return 1;
}
inline int marginal_decode(const std::vector<domain_refine::Pair>& jobs,
                           const std::vector<Orf>& catalog, domain_refine::Ledger& map) {
    int edits = 0, budget = 280000;
    for (auto& job : jobs) {
        const auto& s = job.support;
        if (s.syn < 3 || s.count < 10)
            continue;
        auto& a = catalog[job.q];
        auto& b = catalog[job.t];
        int left = -1, other = -1;
        for (int i = s.first_q; i <= s.last_q; ++i) {
            int j = domain_refine::aligned_residue(a, b, i, map);
            if (j < 0 || a.peptide[i] != b.peptide[j])
                continue;
            int m = i - left - 1, n = j - other - 1;
            if (left >= 0 && m >= 2 && n >= 2 && m <= 88 && n <= 88 && m * n <= budget) {
                bool hole = false;
                for (int k = left + 1; k < i && !hole; ++k)
                    hole = domain_refine::aligned_residue(a, b, k, map) < 0;
                if (hole) {
                    budget -= m * n;
                    edits += marginal_window(a, b, left + 1, other + 1, m, n, map);
                }
            }
            left = i;
            other = j;
        }
    }
    return edits;
}
}  // namespace standalone::posterior_coding
