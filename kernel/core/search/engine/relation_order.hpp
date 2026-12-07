#pragma once
#include <engine/dna_paths.hpp>
#include <engine/value.hpp>

#include <engine/weighted_rank.hpp>
#include <engine/source_weights.hpp>
#include <engine/synonymous_gate.hpp>
#include <engine/phase_rectangles.hpp>
#include <engine/anchored_lex_rank.hpp>

namespace standalone {
using RelationPath = dna::Path;
using RelationPaths = dna::Paths;
inline Value path_value(const RelationPath& p) {
    return Value::object({{"query_start", p.qs},
                          {"query_end", p.qe},
                          {"target_start", p.ts},
                          {"target_end", p.te},
                          {"strand", p.reverse ? "-" : "+"},
                          {"cigar", p.cigar},
                          {"block_id", p.id}});
}
inline Value paths_value(const RelationPaths& ps) {
    Value out = Value::array();
    for (const auto& p : ps)
        out.push(path_value(p));
    return out;
}
inline Value geometry_value(const RelationPath& p) {
    return Value::object(
        {{"query_start", p.qs}, {"query_end", p.qe}, {"target_start", p.ts}, {"target_end", p.te}});
}
inline i64 diagonal(const RelationPath& p) {
    return (p.reverse ? -p.te : p.ts) - p.qs;
}
inline RelationPath span(const RelationPaths& ps) {
    if (ps.empty())
        throw std::logic_error("Empty geometry envelope");
    auto p = ps.front();
    for (auto& x : ps) {
        p.qs = std::min(p.qs, x.qs);
        p.qe = std::max(p.qe, x.qe);
        p.ts = std::min(p.ts, x.ts);
        p.te = std::max(p.te, x.te);
    }
    return p;
}
inline lia_native::Path evidence_path(const RelationPath& p) {
    return {p.qs, p.qe, p.ts, p.te, p.reverse, p.cigar};
}
inline Value evidence_value(const lia_native::Evidence& e) {
    if (!e.valid)
        return Value::object({{"valid", false}, {"reason", e.reason}});
    return Value::object(
        {{"valid", true},
         {"null_model", "markov1"},
         {"paired_bases", e.paired},
         {"matching_bases", e.matching},
         {"alternative_log_probability", e.alternative},
         {"null_log_likelihood_upper_bound", e.null_upper},
         {"path_log_prior", e.prior},
         {"search_opportunities", e.opportunities},
         {"log_search_weighted_evidence", e.weighted},
         {"interpretation", "model_conditional_evidence_not_orthology_probability"}});
}
struct Canonical {
    RelationPaths paths;
    std::vector<std::vector<i64>> sources;
};
inline Canonical relation_runs(const RelationPaths& paths) {
    using Row = std::tuple<i64, i64, i64>;
    std::map<std::pair<bool, i64>, std::vector<Row>> groups;
    for (std::size_t i = 0; i < paths.size(); ++i)
        for (const auto& p : dna::paired_segments(paths[i]))
            groups[{p.reverse, diagonal(p)}].push_back({p.qs, p.qe, i});
    struct Merged {
        RelationPath path;
        std::vector<i64> sources;
    };
    std::vector<Merged> merged;
    for (auto& [key, spans] : groups) {
        auto [reverse, diag] = key;
        std::sort(spans.begin(), spans.end());
        i64 start = -1, end = -1;
        std::set<i64> sources;
        auto emit = [&]() {
            merged.push_back({{start, end, reverse ? -end - diag : start + diag,
                               reverse ? -start - diag : end + diag, reverse,
                               std::to_string(end - start) + "M", ""},
                              std::vector<i64>(sources.begin(), sources.end())});
        };
        for (auto [a, b, i] : spans) {
            if (start < 0) {
                start = a;
                end = b;
                sources = {i};
            } else if (a <= end) {
                end = std::max(end, b);
                sources.insert(i);
            } else {
                emit();
                start = a;
                end = b;
                sources = {i};
            }
        }
        if (start >= 0)
            emit();
    }
    std::stable_sort(merged.begin(), merged.end(), [](const Merged& a, const Merged& b) {
        auto& x = a.path;
        auto& y = b.path;
        return std::tie(x.qs, x.ts, x.reverse, x.qe) < std::tie(y.qs, y.ts, y.reverse, y.qe);
    });
    Canonical out;
    for (std::size_t i = 0; i < merged.size(); ++i) {
        auto& m = merged[i];
        m.path.id = "relation-run-" + std::to_string(i);
        out.paths.push_back(std::move(m.path));
        out.sources.push_back(std::move(m.sources));
    }
    return out;
}
struct Order {
    RelationPaths paths;
    Canonical canonical;
    std::string status = "completed";
    bool reverse = false;
    Value audit = Value::object();
};

inline void refine_coding_order(Order& out, const std::vector<RankRun>& input,
                                const std::vector<i64>& weights,
                                const std::vector<const RelationPath*>& candidates,
                                i64 source_opportunities, const std::string& q,
                                const std::string& t, bool capture_audit) {
    auto details = Value::object(
        {{"status", "unchanged"},
         {"coding_source_opportunities", source_opportunities},
         {"eligible_sources", candidates.size()},
         {"model_evaluations", 0},
         {"model_cache_hits", 0},
         {"qualified_neighborhoods", 0},
         {"exact_anchor_length", 12},
         {"interpretation",
          "sequence_derived_coding_preference_not_CDS_annotation_or_orthology_probability"}});
    auto unchanged = [&](const char* why) {
        details["status"] = why;
        out.audit["anchored_coding"] = std::move(details);
    };
    i64 selected = 0;
    for (auto p : out.paths)
        selected += p.qe - p.qs;
    if (selected == i64(weights.size())) {
        unchanged("all_discovered_pairs_already_selected");
        return;
    }
    if (candidates.empty()) {
        unchanged("no_supported_translated_sources");
        return;
    }
    using Key = std::tuple<i64, i64, i64, i64, bool, std::string>;
    std::map<Key, lia_synonymous::PathScore> cache;
    lia_synonymous::Workspace workspace;
    std::set<std::tuple<i64, i64, i64, i64, bool>> unique;
    const double correction = std::log(double(std::max<i64>(1, source_opportunities)));
    i64 evaluated = 0, hits = 0;
    for (const auto* path : candidates) {
        const auto& p = *path;
        if (!lia_synonymous::whole_frame_gaps(p))
            continue;
        Key key{p.qs, p.qe, p.ts, p.te, p.reverse, p.cigar};
        auto found = cache.find(key);
        if (found == cache.end()) {
            auto score = lia_synonymous::score_path(q, t, p, workspace);
            found = cache.emplace(std::move(key), score).first;
            ++evaluated;
        } else
            ++hits;
        if (found->second.score - correction >= std::log(100.))
            unique.emplace(p.qs, p.qe, p.ts, p.te, p.reverse);
    }
    details["model_evaluations"] = evaluated;
    details["model_cache_hits"] = hits;
    details["qualified_neighborhoods"] = unique.size();
    if (unique.empty()) {
        unchanged("no_qualified_coding_neighborhoods");
        return;
    }
    std::vector<lia_protein_priority::Rectangle> rectangles;
    for (auto [qs, qe, ts, te, reverse] : unique)
        rectangles.push_back({qs, qe, ts, te, reverse});
    auto mask = lia_protein_priority::mask(input, rectangles);
    std::vector<RankRun> baseline;
    for (auto p : out.paths)
        baseline.push_back({p.qs, p.qe, p.ts, p.te, p.reverse ? -1 : 1});
    int direction = out.reverse ? -1 : 1;
    auto required = lia_anchored::exact_anchors(baseline, q, t, direction);
    const bool shared_anchors = !std::getenv("LIA_NO_SHARED_CODING_ANCHORS");
    if (shared_anchors && !required.empty()) {
        // The count and density orders see the same canonical candidate pool.
        // Preserve the existing density direction and all source evidence.
        const bool count_support = std::getenv("LIA_NO_COUNT_REPRESENTATIVE") != nullptr;
        std::vector<i64> ones(weights.size(), 1),
            uniform_support(count_support ? 4 * input.size() : 0);
        i64 uniform_meta[5]{};
        std::unique_ptr<RankResult> uniform(
            lia_weighted_order::rank(input.data(), input.size(), weights.size(), ones.data(),
                                     uniform_support.data(), uniform_meta, count_support));
        auto other = lia_anchored::exact_anchors(uniform->paths, q, t, direction);
        std::vector<std::pair<i64, i64>> common;
        std::set_intersection(required.begin(), required.end(), other.begin(), other.end(),
                              std::back_inserter(common));
        details["density_exact_anchor_pairs"] = required.size();
        details["shared_exact_anchor_pairs"] = common.size();
        details["count_order_direction"] = uniform_meta[3] == 1 ? "+" : "-";
        details["anchor_selection"] =
            common.empty() ? "density_fallback_empty_shared_set" : "shared_count_density_exact12";
        if (!common.empty())
            required = std::move(common);
    }
    details["required_anchor_pairs"] = required.size();
    auto proposal =
        lia_anchored::rank(input, weights, mask, direction, required, capture_audit, true);
    details["feasible_pairs"] = proposal.feasible;
    if (proposal.skipped) {
        unchanged("coding_preference_only_on_forced_anchors");
        return;
    }
    bool same = proposal.result.paths.size() == out.paths.size();
    if (same)
        for (std::size_t i = 0; i < out.paths.size(); ++i) {
            auto a = proposal.result.paths[i];
            const auto& b = out.paths[i];
            if (a.qs != b.qs || a.qe != b.qe || a.ts != b.ts || a.te != b.te ||
                (a.strand != 1) != b.reverse) {
                same = false;
                break;
            }
        }
    if (same) {
        unchanged("constrained_optimum_preserves_density_order");
        return;
    }
    auto baseline_audit = std::move(out.audit);
    out.paths.clear();
    for (auto p : proposal.result.paths)
        out.paths.push_back({p.qs, p.qe, p.ts, p.te, p.strand != 1,
                             std::to_string(p.qe - p.qs) + "M",
                             "order-run-" + std::to_string(out.paths.size())});
    auto support = Value::array();
    if (capture_audit)
        for (std::size_t i = 0; i < input.size(); ++i) {
            auto s = proposal.support[i];
            support.push(
                Value::object({{"run_index", i},
                               {"source_original_path_indices", values(out.canonical.sources[i])},
                               {"paired_bases", input[i].qe - input[i].qs},
                               {"feasible_bases", s.feasible},
                               {"representative_bases", s.selected},
                               {"on_some_optimal_path_bases", s.optimal}}));
        }
    details["status"] = "changed_between_fixed_anchors";
    out.audit = Value::object(
        {{"schema_version", "anchored-coding-order-1"},
         {"status", "completed"},
         {"pair_states", weights.size()},
         {"pair_budget", 2000000},
         {"original_path_count", baseline_audit.at("original_path_count")},
         {"canonical_run_count", input.size()},
         {"dropped_evidence_pairs", 0},
         {"constraints_filtered_pairs", i64(weights.size()) - proposal.feasible},
         {"representative_direction", direction == 1 ? "+" : "-"},
         {"local_orientation_exception_pairs", proposal.exceptions},
         {"ranking_objective",
          "lexicographic_coding_neighborhood_count_then_source_density_between_exact_anchors"},
         {"ranking_score", Value::object({{"coding_neighborhood_pairs", proposal.score.coding},
                                          {"source_density_sum", proposal.score.evidence}})},
         {"ranking_score_units", "two_separate_integer_objectives_not_a_calibrated_posterior"},
         {"base_alignments", capture_audit ? paths_value(out.paths) : Value::array()},
         {"run_support", std::move(support)},
         {"anchored_coding", std::move(details)},
         {"baseline_density_order", std::move(baseline_audit)},
         {"limitations",
          Value::array({"sequence_coding_signature_not_annotation_or_orthology_truth",
                        "raw_coding_candidates_can_be_false",
                        shared_anchors
                            ? "baseline_global_direction_and_chosen_exact_anchors_are_fixed"
                            : "baseline_global_direction_and_exact_anchors_are_fixed",
                        "support_is_conditional_on_these_constraints",
                        "all_original_paths_remain_in_the_graph"})}});
}

inline Order rank_order(const RelationPaths& paths, bool capture_audit = true,
                        const std::string* query = nullptr, const std::string* target = nullptr,
                        int weighting = 0) {
    Order out;
    out.canonical = relation_runs(paths);
    auto& runs = out.canonical.paths;
    i64 count = 0;
    for (auto& p : runs)
        count += p.qe - p.qs;
    out.audit = Value::object(
        {{"schema_version", "paired-order-prototype-1"},
         {"pair_states", count},
         {"pair_budget", 2000000},
         {"original_path_count", paths.size()},
         {"canonical_run_count", runs.size()},
         {"dropped_evidence_pairs", 0},
         {"interpretation", "best_among_discovered_position_order_representative_not_orthology"},
         {"limitations",
          Value::array({"local_inversions_require_separate_branch", "true_copies_are_not_unique",
                        "missing_candidates_can_change_backbone",
                        "paired_coverage_is_not_sequence_likelihood"})},
         {"status", "completed"},
         {"base_alignments", Value::array()},
         {"run_support", Value::array()}});
    if (count > 2000000) {
        out.status = "not_ranked_pair_budget_exceeded";
        out.audit["status"] = out.status;
        return out;
    }
    if (!count) {
        out.audit["best_chain_score"] = 0;
        return out;
    }
    std::vector<RankRun> input;
    for (auto& p : runs)
        input.push_back(
            {p.qs, p.qe, p.ts, p.te,
             p.reverse
                 ? -1
                 : 1});  // Complete all-optimal support is consumed only by the audit rows below.
    // Scores, orientation, representative ties and coding constraints still run.
    const bool density_support =
        capture_audit || std::getenv("LIA_NO_DENSITY_REPRESENTATIVE") != nullptr;
    std::vector<i64> support((!weighting || density_support) ? 4 * runs.size() : 0);
    i64 meta[5];
    std::unique_ptr<RankResult> result;
    const bool coding_enabled = weighting && !std::getenv("LIA_NO_ANCHORED_CODING");
    std::vector<i64> density_weights;
    std::vector<const RelationPath*> coding_candidates;
    i64 coding_sources = 0;
    if (weighting) {
        if (!query || !target || weighting != 2)
            throw std::invalid_argument("Invalid source weighting");
        lia_native::GammaCache gamma;
        std::vector<lia_weighted_order::Segment> sources;
        for (const auto& path : paths) {
            auto ev = lia_native::score_evidence(*query, *target, evidence_path(path), gamma);
            i64 weight = 1;
            if (ev.valid && ev.paired > 0) {
                double density =
                    100. * (ev.alternative - ev.null_upper + ev.prior) / double(ev.paired);
                if (!std::isfinite(density) || density > double(INT64_MAX / 2000000 - 1))
                    throw std::overflow_error("Source density range");
                if (density > 0)
                    weight += i64(std::floor(density));
            }
            if (coding_enabled && lia_synonymous::translated_source(path.id)) {
                ++coding_sources;
                if (ev.valid && ev.weighted >= std::log(100.))
                    coding_candidates.push_back(&path);
            }
            for (const auto& r : dna::paired_segments(path))
                sources.push_back({r.qs, r.qe, diagonal(r), weight, r.reverse});
        }
        density_weights = lia_weighted_order::weights(input, sources, count);
        result.reset(lia_weighted_order::rank(input.data(), input.size(), count,
                                              density_weights.data(), support.data(), meta,
                                              density_support));
        out.audit["ranking_objective"] = "maximum_source_evidence_density_weighted_order";
        out.audit["ranking_weight_rule"] = "1+max(0,floor(100*(alternative-null+prior)/paired)); "
                                           "maximum over sources containing each pair";
        out.audit["ranking_score_units"] =
            "positive source weight, not paired count or a calibrated posterior";
    } else
        result.reset(static_cast<RankResult*>(
            lia_rank(input.data(), input.size(), count, support.data(), meta)));
    if (!result)
        throw std::runtime_error(lia_error());
    for (auto p : result->paths)
        out.paths.push_back({p.qs, p.qe, p.ts, p.te, p.strand != 1,
                             std::to_string(p.qe - p.qs) + "M",
                             "order-run-" + std::to_string(out.paths.size())});
    out.reverse = meta[3] != 1;
    auto rows = Value::array();
    if (capture_audit)
        for (std::size_t i = 0; i < runs.size(); ++i)
            rows.push(
                Value::object({{"run_index", i},
                               {"source_original_path_indices", values(out.canonical.sources[i])},
                               {"paired_bases", runs[i].qe - runs[i].qs},
                               {"representative_bases", support[4 * i]},
                               {"on_some_optimal_path_bases", support[4 * i + 1]},
                               {"min_best_path_loss", support[4 * i + 2]},
                               {"max_best_path_loss", support[4 * i + 3]}}));
    out.audit["best_chain_score"] = meta[0];
    out.audit["representative_direction"] = out.reverse ? "-" : "+";
    out.audit["orientation_scores"] = Value::object({{"+", meta[1]}, {"-", meta[2]}});
    out.audit["local_orientation_exception_pairs"] = meta[4];
    if (capture_audit)
        out.audit["base_alignments"] = paths_value(out.paths);
    out.audit["run_support"] = std::move(rows);
    if (coding_enabled)
        refine_coding_order(out, input, density_weights, coding_candidates, coding_sources, *query,
                            *target, capture_audit);
    return out;
}
}  // namespace standalone
