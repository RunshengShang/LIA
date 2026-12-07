#pragma once
#include <alignment/affine.hpp>
#include <set>
namespace locus_graph {
inline const bool trace_near_optimal_enabled =
    std::getenv("LIA_NO_NEAR_OPTIMAL_CONSENSUS") == nullptr;
#include <alignment/near_optimal_consensus.inc>
// Intersection of all paths within a supplied score deficit, in the same band.
// Tolerance zero gives the exact all-optimal intersection. A paired
// column is emitted only if its query base cannot be gapped or paired elsewhere
// on any included path. This identifies score sensitivity, not ancestry certainty.
inline std::set<std::pair<int, int>>
mandatory_pairs(const std::string& q, const std::string& t, const competitive::Config& cfg,
                int tolerance = 0, std::set<std::pair<int, int>>* plausible = nullptr,
                std::set<std::pair<int, int>>* strict = nullptr,
                competitive::Alignment* alignment = nullptr) {
    if (plausible)
        plausible->clear();
    if (strict)
        strict->clear();
    if (tolerance < 0)
        throw std::invalid_argument("Negative score tolerance");
    int m = q.size(), n = t.size(), band = cfg.band + std::abs(m - n), width = 2 * band + 1;
    // Decode once per input, not once per DP cell in both passes.
    static constexpr int scores[5][5] = {{91, -114, -31, -123, -1000},
                                         {-114, 100, -125, -31, -1000},
                                         {-31, -125, 100, -114, -1000},
                                         {-123, -31, -114, 91, -1000},
                                         {-1000, -1000, -1000, -1000, -1000}};
    std::vector<unsigned char> qb(m), tb(n);
    for (int i = 0; i < m; ++i) {
        int x = competitive::base(q[i]);
        qb[i] = x < 0 ? 4 : x;
    }
    for (int j = 0; j < n; ++j) {
        int x = competitive::base(t[j]);
        tb[j] = x < 0 ? 4 : x;
    }
    constexpr int neg = -1000000000;
    using Cell = std::array<int, 3>;
    const Cell absent{neg, neg, neg};
    std::vector<Cell> f(std::size_t(m + 1) * width, absent);
    auto valid = [&](int i, int j) {
        return i >= 0 && i <= m && j >= 0 && j <= n && std::abs(j - i) <= band;
    };
    auto at = [&](int i, int j) { return std::size_t(i) * width + j - i + band; };
    auto get = [&](const std::vector<Cell>& a, int i, int j) -> Cell {
        return valid(i, j) ? a[at(i, j)] : absent;
    };
    auto best = [](Cell c) { return std::max(c[0], std::max(c[1], c[2])); };
    f[at(0, 0)][0] = 0;
    for (int i = 0; i <= m; ++i) {
        auto* current_row = f.data() + std::size_t(i) * width;
        const auto* previous_row = i ? current_row - width : nullptr;
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j) {
            const int k = j - i + band;
            auto& c = current_row[k];
            // Loop bounds already prove sequence bounds. In band-relative storage,
            // the three predecessors are at k, k+1 and k-1 respectively.
            if (i && j)
                c[0] = best(previous_row[k]) + scores[qb[i - 1]][tb[j - 1]];
            if (i) {
                const auto& p = k + 1 < width ? previous_row[k + 1] : absent;
                c[1] = std::max(p[0] - cfg.gap_open - cfg.gap_extend, p[1] - cfg.gap_extend);
            }
            if (j) {
                const auto& p = k ? current_row[k - 1] : absent;
                c[2] = std::max(p[0] - cfg.gap_open - cfg.gap_extend, p[2] - cfg.gap_extend);
            }
        }
    }
    int optimum = best(f[at(m, n)]);
    // The forward recurrence is identical to competitive::align(..., false).
    // Reconstruct its deterministic ties directly from this already computed
    // matrix. Admission and charged cells remain the caller's original policy.
    if (alignment) {
        *alignment = {};
        auto& out = *alignment;
        for (int i = 1; i <= m; ++i)
            out.cells += std::min(n, i + band) - std::max(0, i - band) + 1;
        if (optimum > neg / 2) {
            auto state = [](const Cell& cell) {
                int k = 0;
                for (int j = 1; j < 3; ++j)
                    if (cell[j] > cell[k])
                        k = j;
                return k;
            };
            out.nq = m;
            out.nt = n;
            out.score = optimum;
            int i = m, j = n, k = state(f[at(m, n)]);
            while (i || j) {
                int parent = 0;
                if (k == 0) {
                    if (!i || !j)
                        throw std::logic_error("Invalid shared affine trace");
                    parent = state(get(f, i - 1, j - 1));
                    out.ops += q[i - 1] == t[j - 1] && competitive::base(q[i - 1]) >= 0 ? '=' : 'X';
                    --i;
                    --j;
                } else if (k == 1) {
                    if (!i)
                        throw std::logic_error("Invalid shared insertion trace");
                    auto prev = get(f, i - 1, j);
                    parent =
                        prev[1] - cfg.gap_extend > prev[0] - cfg.gap_open - cfg.gap_extend ? 1 : 0;
                    out.ops += 'I';
                    --i;
                } else {
                    if (!j)
                        throw std::logic_error("Invalid shared deletion trace");
                    auto prev = get(f, i, j - 1);
                    parent =
                        prev[2] - cfg.gap_extend > prev[0] - cfg.gap_open - cfg.gap_extend ? 2 : 0;
                    out.ops += 'D';
                    --j;
                }
                k = parent;
            }
            std::reverse(out.ops.begin(), out.ops.end());
            out.completed = true;
        }
    }
    // Confine reduced-cost arithmetic to the normal bounded locus calls.
    if (trace_near_optimal_enabled && m >= 8 && m <= 4096 && n >= 8 && n <= 4096 &&
        cfg.gap_open >= 0 && cfg.gap_open <= 1000 && cfg.gap_extend >= 0 &&
        cfg.gap_extend <= 1000 && tolerance <= 512 && optimum > neg / 2) {
        return near_optimal_consensus(
            f, m, n, band, optimum, cfg.gap_open, cfg.gap_extend, tolerance, neg,
            [&](int i, int j) { return scores[qb[i]][tb[j]]; }, plausible, strict);
    }
    std::vector<Cell> current(width, absent), next(width, absent);
    std::set<std::pair<int, int>> result;
    for (int i = m; i >= 0; --i) {
        std::fill(current.begin(), current.end(), absent);
        for (int j = std::min(n, i + band); j >= std::max(0, i - band); --j) {
            const int k = j - i + band;
            auto& cell = current[k];
            if (i == m && j == n) {
                cell = {0, 0, 0};
                continue;
            }
            int diagonal = i < m && j < n ? next[k][0] + scores[qb[i]][tb[j]] : neg;
            const auto& ins = k ? next[k - 1] : absent;
            const auto& del = k + 1 < width ? current[k + 1] : absent;
            cell = {std::max({diagonal, ins[1] - cfg.gap_open - cfg.gap_extend,
                              del[2] - cfg.gap_open - cfg.gap_extend}),
                    std::max(diagonal, ins[1] - cfg.gap_extend),
                    std::max(diagonal, del[2] - cfg.gap_extend)};
        }
        if (i == 0) {
            if (current[band][0] != optimum)
                throw std::logic_error("Consensus forward/backward mismatch");
            break;
        }
        bool may_gap = false, strict_gap = false;
        int only = -1, hits = 0, strict_only = -1, strict_hits = 0;
        for (int j = std::max(0, i - band); j <= std::min(n, i + band); ++j) {
            const auto& a = f[at(i, j)];
            const auto& z = current[j - i + band];
            if (a[1] > neg / 2 && z[1] > neg / 2 && a[1] + z[1] == optimum)
                strict_gap = true;
            if (j && a[0] > neg / 2 && z[0] > neg / 2 && a[0] + z[0] == optimum) {
                strict_only = j - 1;
                ++strict_hits;
            }
            if (a[1] > neg / 2 && z[1] > neg / 2 && a[1] + z[1] >= optimum - tolerance)
                may_gap = true;
            if (j && a[0] > neg / 2 && z[0] > neg / 2 && a[0] + z[0] >= optimum - tolerance) {
                only = j - 1;
                ++hits;
                if (plausible)
                    plausible->emplace(i - 1, j - 1);
            }
        }
        if (strict && !strict_gap && strict_hits == 1)
            strict->emplace(i - 1, strict_only);
        if (!may_gap && hits == 1)
            result.emplace(i - 1, only);
        current.swap(next);
    }
    return result;
}
}  // namespace locus_graph
