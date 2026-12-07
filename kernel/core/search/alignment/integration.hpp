#pragma once
#include <alignment/search.hpp>
#include <alignment/protein_splice.hpp>
namespace standalone {
inline std::vector<competitive::Point> competitive_points(const RelationPaths& paths) {
    std::vector<competitive::Point> out;
    std::size_t count = 0;
    for (const auto& p : paths)
        dna::runs(p, [&](i64, i64, i64 n, char op) {
            if (op == 'M' || op == '=' || op == 'X')
                count += n;
        });
    out.reserve(count);
    for (const auto& p : paths)
        dna::runs(p, [&](i64 x, i64 v, i64 n, char op) {
            if (op != 'M' && op != '=' && op != 'X')
                return;
            for (i64 k = 0; k < n; ++k)
                out.push_back({int(x + k), int(p.reverse ? -v - 1 - k : v + k), p.reverse});
        });
    if (!std::is_sorted(out.begin(), out.end()))
        std::sort(out.begin(), out.end());
    return out;
}
inline RelationPaths competitive_paths(const std::vector<competitive::Point>& points) {
    RelationPaths out;
    competitive::Point prev{-2, -2, false};
    for (auto p : points) {
        if (!out.empty() && p.q == prev.q + 1 && p.t == prev.t + (p.reverse ? -1 : 1) &&
            p.reverse == prev.reverse) {
            auto& r = out.back();
            r.qe = p.q + 1;
            r.ts = std::min<i64>(r.ts, p.t);
            r.te = std::max<i64>(r.te, p.t + 1);
        } else
            out.push_back({p.q, p.q + 1, p.t, p.t + 1, p.reverse, "1M",
                           "competitive-" + std::to_string(out.size())});
        prev = p;
    }
    for (auto& p : out)
        p.cigar = std::to_string(p.qe - p.qs) + "M";
    return out;
}
inline PhaseResult competitive_refine(const std::string& q, const std::string& t,
                                      const RelationPaths& original,
                                      const std::vector<TerminalPath>& sensitive,
                                      const std::vector<TerminalPath>& near) {
    auto input = competitive_points(original);
    auto selected = phase_detail::pairs(original);
    phase_detail::Pairs protect;
    for (const auto* branch : {&sensitive, &near})
        for (const auto& row : *branch) {
            const auto& p = row.path;
            if (p.score < 30)
                continue;
            auto pp = phase_detail::pairs({relation_path(p)});
            if (pp.size() < 90)
                continue;
            auto common = phase_detail::intersection(pp, selected);
            if (common.size() < .6 * pp.size())
                continue;
            protect.insert(common.begin(), common.end());
        }
    // Do not move an established exact 16-base core merely to another copy.
    for (std::size_t a = 0; a < input.size();) {
        auto p = input[a];
        if (q[p.q] != (p.reverse ? competitive::complement(t[p.t]) : t[p.t]) ||
            competitive::base(q[p.q]) < 0) {
            ++a;
            continue;
        }
        std::size_t b = a + 1;
        while (b < input.size()) {
            auto x = input[b], y = input[b - 1];
            if (x.q != y.q + 1 || x.reverse != p.reverse || x.t != y.t + (p.reverse ? -1 : 1) ||
                competitive::base(q[x.q]) < 0 ||
                q[x.q] != (p.reverse ? competitive::complement(t[x.t]) : t[x.t]))
                break;
            ++b;
        }
        if (b - a >= 16)
            for (auto z = a; z < b; ++z)
                protect.emplace(input[z].q, input[z].t, input[z].reverse);
        a = b;
    }
    std::vector<competitive::Point> required;
    for (auto [x, y, s] : protect)
        required.push_back({int(x), int(y), s});
    competitive::Stats stats;
    auto refined = competitive::refine(q, t, input, stats, competitive::Config{}, required);
    competitive::SearchStats search;
    if (competitive::discovery_enabled) {
        auto candidates = competitive::discover(q, t, search);
        refined = competitive::compete(q, t, refined, candidates, search, required);
    }
    std::vector<lia_native::Path> selected_paths, protected_paths;
    for (const auto& p : competitive_paths(refined))
        selected_paths.push_back(evidence_path(p));
    for (const auto& p : competitive_paths(required))
        protected_paths.push_back(evidence_path(p));
    auto filtered = lia_block_graph::refine(q, t, selected_paths, protected_paths, {});
    refined.erase(
        std::remove_if(refined.begin(), refined.end(),
                       [&](auto p) { return filtered.removed.count({p.q, p.t, p.reverse}); }),
        refined.end());
    PhaseResult out;
    out.paths = competitive_paths(refined);

    out.audit = Value::object({{"status", "completed"},
                               {"unsupported_removed", filtered.removed.size()},
                               {"protected_pairs", required.size()},
                               {"anchors", stats.anchors},
                               {"local_attempts", stats.attempts},
                               {"local_accepts", stats.accepted},
                               {"local_cells", stats.cells},
                               {"blocked", stats.blocked},
                               {"seed_hits", search.seeds},
                               {"hsps", search.hsps},
                               {"search_cells", search.cells},
                               {"proposals", search.proposals},
                               {"accepted_proposals", search.accepted},
                               {"search_truncations", search.truncated},
                               {"objective", "Sequence-only affine competition with exact and "
                                             "inferred protein anchors; no annotation inputs"}});
    return out;
}
inline PhaseResult protein_refine_full(const std::string& q, const std::string& t,
                                       const RelationPaths& original,
                                       const std::vector<TerminalPath>& sensitive,
                                       const std::vector<TerminalPath>& near) {
    auto selected = phase_detail::pairs(original);
    phase_detail::Pairs protected_coding;
    for (const auto* branch : {&sensitive, &near})
        for (const auto& row : *branch) {
            const auto& p = row.path;
            if (p.score < 30)
                continue;
            auto pp = phase_detail::pairs({relation_path(p)});
            if (pp.size() < 90)
                continue;
            auto common = phase_detail::intersection(pp, selected);
            if (common.size() < .6 * pp.size())
                continue;
            protected_coding.insert(common.begin(), common.end());
        }
    std::vector<competitive::Point> required;
    for (auto [x, y, s] : protected_coding)
        required.push_back({int(x), int(y), s});
    protein_splice::Stats s;
    auto output = protein_splice::refine(q, t, competitive_points(original), s,
                                         protein_splice::Config{}, required);
    PhaseResult out;
    out.paths = competitive_paths(output);
    out.audit =
        Value::object({{"status", "completed"},
                       {"orfs", s.orfs},
                       {"anchored", s.anchored},
                       {"jobs", s.jobs},
                       {"cells", s.cells},
                       {"proposals", s.proposals},
                       {"accepted", s.accepted},
                       {"corridor_rejects", s.corridor_rejects},
                       {"phase_rejects", s.phase_rejects},
                       {"protected_rejects", s.protected_rejects},
                       {"score_rejects", s.score_rejects},
                       {"budget_rejects", s.budget_rejects},
                       {"added_during_updates", s.added},
                       {"removed_during_updates", s.removed},
                       {"split_codons", s.split_codons},
                       {"subcodon_flanks", s.subcodon_flanks},
                       {"method", "Inferred ORFs, anchor-bounded miniprot SIMD splice extension, "
                                  "coding-phase evidence and local collinearity; FASTA only"}});
    return out;
}
}  // namespace standalone
