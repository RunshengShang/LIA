#pragma once
#include <engine/coherent_fast.hpp>
#include <engine/anchor_rescue.hpp>
#include <engine/component_exchange.hpp>
#include <engine/phase_polish.hpp>
#include <engine/timing.hpp>
#include <alignment/block_filter.hpp>
#include <alignment/integration.hpp>
#include <alignment/coding_edges.hpp>
#include <alignment/locus_graph.hpp>
#include <alignment/endpoints.hpp>
#include <alignment/discovery.hpp>
#include <alignment/coding_rescue.hpp>
#include <alignment/coding_augment.hpp>
#include <alignment/coding_paths.hpp>
#include <alignment/anchored_coding.hpp>
#include <alignment/coordinate_refine.hpp>

namespace standalone {
inline Value selected_value(const RelationPaths& paths) {
    auto result = Value::object({{"status", "completed"}});
    result["base_alignments"] = paths_value(paths);
    return result;
}
inline void append_values(Value& to, Value&& from) {
    auto& a = std::get<Value::Array>(to.data);
    auto& b = std::get<Value::Array>(from.data);
    a.reserve(a.size() + b.size());
    a.insert(a.end(), std::make_move_iterator(b.begin()), std::make_move_iterator(b.end()));
}
inline void prepend_paths(Value& graph, const RelationPaths& paths) {
    auto next = paths_value(paths);
    append_values(next, std::move(graph["base_alignments"]));
    graph["base_alignments"] = std::move(next);
}
inline void erase_field(Value& value, const std::string& key) {
    std::get<Value::Object>(value.data).erase(key);
}

// The graph retains original alternatives/history. Primary metrics must use
// selected.base_alignments, never the union of graph evidence.
inline Value finish_full(const std::string& q, const std::string& t, const PostSearch& post,
                         const Selection& core, const std::vector<TerminalPath>& sensitive,
                         const std::vector<TerminalPath>& near, Timings& timings, bool audit,
                         bool independent = false, bool recover = false, unsigned threads = 1) {
    if (std::get<std::string>(core.representative.audit.at("status").data) != "completed")
        throw std::runtime_error("Core representative incomplete");
    CoherentExact coherent;
    timings.run("coherent_exact",
                [&]() { coherent = coherent_exact_fast(q, t, post.local, post.raw); });
    Value result = std::move(coherent.audit);
    if (audit)
        result["pre_reselection"] = selected_value(post.local);
    if (audit)
        result["raw_candidates"] = paths_value(post.raw);
    rescue::FixedAlignmentCache fixed;
    AnchorRescue rescued;
    timings.run("anchor_rescue", [&]() {
        rescued = anchor_rescue(q, t, coherent.paths, &fixed, rescue::Config{}, independent);
    });

    result["supported_block_graph"]["interpretation"] =
        "primary plus retained previous sequence-supported alternatives; not a multiple-hit "
        "coverage score";
    result["limitations"].push("Sequence-only anchored gapped refinement.");
    if (audit)
        append_values(result["raw_candidates"], paths_value(rescued.accepted));
    result["anchor_guided_rescue"] = std::move(rescued.audit);
    result["anchor_guided_rescue"]["execution_mode"] = "fresh_end_to_end";
    ComponentExchange component;
    timings.run("component_exchange", [&]() {
        component = component_exchange(q, t, rescued.paths, &fixed, independent);
    });

    if (audit)
        result["supported_block_graph"]["component_corridor_exchange_evidence"] =
            component.audit.at("audit");
    if (audit)
        append_values(result["raw_candidates"], paths_value(component.accepted));
    result["component_corridor_exchange"] = std::move(component.audit);
    result["component_corridor_exchange"]["execution_mode"] = "fresh_end_to_end";
    if (audit)
        result["pre_coding_refinement"] = selected_value(component.paths);
    PhaseResult phase;
    timings.run("phase_polish",
                [&]() { phase = phase_polish(q, t, component.paths, sensitive, near); });
    if (audit)
        result["pre_locus_graph"] = selected_value(phase.paths);
    locus_graph::Result locus;
    if (competitive::enabled) {
        timings.run("locus_graph", [&]() {
            locus_graph::Config cfg;
            cfg.threads = threads;
            locus = locus_graph::refine(q, t, competitive_points(phase.paths), {}, cfg);
        });
        phase.paths = competitive_paths(locus.pairs);
        Value counts = Value::object({});
        for (const auto& [key, value] : locus.counts)
            counts[key] = value;
        Value decisions = Value::array({});
        for (const auto& a : locus.audit)
            decisions.push(Value::object({{"query_start", a.qs},
                                          {"query_end", a.qe},
                                          {"oriented_target_start", a.us},
                                          {"oriented_target_end", a.ue},
                                          {"reverse", a.reverse},
                                          {"decision", a.decision},
                                          {"kind", a.kind},
                                          {"added", a.added},
                                          {"removed", a.removed},
                                          {"gain", a.gain}}));
        result["locus_graph"] = Value::object(
            {{"status", "completed"},
             {"counts", std::move(counts)},
             {"decisions", std::move(decisions)},
             {"objective", "Immutable shared-boundary DNA/coding graph; structural unpaired edges; "
                           "optimal-path ambiguity; two-axis capacity; nucleotide substitutions "
                           "reported separately from coordinate FP"}});
    }
    if (audit)
        result["pre_endpoint_recovery"] = selected_value(phase.paths);
    if (endpoint_recovery::ends_enabled || endpoint_recovery::micro_enabled) {
        endpoint_recovery::Result endpoint;
        timings.run("endpoint_recovery", [&]() {
            endpoint = endpoint_recovery::refine(q, t, competitive_points(phase.paths));
        });
        phase.paths = competitive_paths(endpoint.pairs);
        Value counts = Value::object({});
        for (const auto& [key, value] : endpoint.counts)
            counts[key] = value;
        result["endpoint_recovery"] = Value::object(
            {{"status", "completed"},
             {"counts", std::move(counts)},
             {"ends_enabled", endpoint_recovery::ends_enabled},
             {"microgaps_enabled", endpoint_recovery::micro_enabled},
             {"method", "Six-frame coding context; anchored codon endpoint competition; protected "
                        "primary cores; independently scored novel homology; occupied-coordinate "
                        "conflict checks; no annotation inputs"}});
    }
    if (audit)
        result["pre_coding_rescue"] = selected_value(phase.paths);
    if (coding_rescue::enabled) {
        coding_rescue::Result rescued;
        std::vector<coding_rescue::Candidate> proposals;
        coding_rescue::ProposalChecks proposal_checks;
        auto* checks = coding_rescue::reuse_candidate_evidence() ? &proposal_checks : nullptr;
        timings.run("coding_rescue", [&]() {
            coding_rescue::Config cfg;
            cfg.threads = threads;
            rescued = coding_rescue::refine(q, t, competitive_points(phase.paths), cfg, &proposals,
                                            checks);
        });
        phase.paths = competitive_paths(rescued.pairs);
        Value counts = Value::object({});
        for (const auto& [key, value] : rescued.counts)
            counts[key] = value;
        result["coding_rescue"] =
            Value::object({{"status", "completed"},
                           {"counts", std::move(counts)},
                           {"method", "Rare short protein seeds; six-frame coding evidence; "
                                      "reciprocal conflict competition; protected exact cores and "
                                      "conserved locus support; no annotation inputs"},
                           {"reduced_seeds_enabled", coding_rescue::reduced_enabled},
                           {"protein_score_calibration", "score"}});
        if (coding_augment::enabled) {
            coding_rescue::Result augmented;
            timings.run("coding_augmentation", [&]() {
                augmented = coding_augment::refine(q, t, rescued.pairs, &proposals, checks);
            });
            phase.paths = competitive_paths(augmented.pairs);
            Value ac = Value::object({});
            for (const auto& [key, value] : augmented.counts)
                ac[key] = value;
            result["coding_augmentation"] = Value::object(
                {{"status", "completed"},
                 {"counts", std::move(ac)},
                 {"method", "Local alternating conflict components; retain all previously occupied "
                            "positions on both axes; preserve exact cores; require coding evidence "
                            "and unchanged flanks"}});
        }
        if (coding_paths::enabled) {
            coding_rescue::Result augmented;
            timings.run("coding_paths", [&]() {
                augmented =
                    coding_paths::refine(q, t, competitive_points(phase.paths), proposals, checks);
            });
            phase.paths = competitive_paths(augmented.pairs);
            Value ac = Value::object({});
            for (const auto& [key, value] : augmented.counts)
                ac[key] = value;
            result["coding_paths"] = Value::object(
                {{"status", "completed"},
                 {"counts", std::move(ac)},
                 {"method",
                  "Feasible alternating augmenting paths followed by affected-codon evidence; "
                  "preserve both occupied coordinate sets, exact cores, and flanking support"}});
        }
    }
    if (audit)
        result["pre_splice_recovery"] = selected_value(phase.paths);
    if (anchored_coding::enabled) {
        coding_rescue::Result repaired;
        timings.run("splice_recovery", [&]() {
            repaired = anchored_coding::refine(q, t, competitive_points(phase.paths));
        });
        phase.paths = competitive_paths(repaired.pairs);
        Value counts = Value::object({});
        for (const auto& [key, value] : repaired.counts)
            counts[key] = value;
        result["splice_recovery"] = Value::object(
            {{"status", "completed"},
             {"counts", std::move(counts)},
             {"method",
              "Bounded codon-profile alignment between conserved anchors; canonical splice repair; "
              "preserve exact cores and supported exonic codons; no annotation inputs"},
             {"score_calibration", "score"}});
    }
    if (audit)
        result["pre_cds_discovery"] = selected_value(phase.paths);
    if (cds_discovery::enabled) {
        cds_discovery::Result discovered;
        timings.run("cds_discovery", [&]() {
            discovered = cds_discovery::refine(q, t, competitive_points(phase.paths));
        });
        phase.paths = competitive_paths(discovered.pairs);
        Value counts = Value::object({});
        for (const auto& [key, value] : discovered.counts)
            counts[key] = value;
        result["cds_discovery"] = Value::object(
            {{"status", "completed"},
             {"counts", std::move(counts)},
             {"method", "Rare four-residue seeds; bounded anchored protein extension; independent "
                        "new-fragment evidence; conservative endpoints; immutable input pairs"},
             {"protein_score_calibration", "score"}});
    }
    if (audit)
        result["pre_coordinate_refinement"] = selected_value(phase.paths);
    if (coordinate_refine::enabled) {
        coding_rescue::Result repaired;
        timings.run("coordinate_refinement", [&]() {
            repaired = coordinate_refine::refine(q, t, competitive_points(phase.paths), [&] {
                coordinate_refine::Config cfg;
                cfg.threads = threads;
                return cfg;
            }());
        });
        phase.paths = competitive_paths(repaired.pairs);
        Value counts = Value::object({});
        for (const auto& [key, value] : repaired.counts)
            counts[key] = value;
        result["coordinate_refinement"] = Value::object(
            {{"status", "completed"},
             {"counts", std::move(counts)},
             {"method",
              "Bounded score-ensemble coordinate decoding between exact anchors; conservative "
              "shared-reading-frame protection; no annotations or truth input"},
             {"weight_calibration", "normalized_path_weights"},
             {"posterior_threshold", 0.25},
             {"temperature", 1.0}});
    }
    result["selected"] = selected_value(phase.paths);
    // Move the graph history once, preserving its exact original order.
    auto graph_paths = paths_value(phase.paths);
    auto& graph_array = std::get<Value::Array>(graph_paths.data);
    graph_array.reserve(
        graph_array.size() + rescued.paths.size() + component.accepted.size() +
        std::get<Value::Array>(result["supported_block_graph"]["base_alignments"].data).size());
    append_values(graph_paths, paths_value(rescued.paths));
    append_values(graph_paths, std::move(result["supported_block_graph"]["base_alignments"]));
    append_values(graph_paths, paths_value(component.accepted));
    result["supported_block_graph"]["base_alignments"] = std::move(graph_paths);
    result["coding_evidence_refinement"] = std::move(phase.audit);
    result["coding_evidence_refinement"]["execution_mode"] = "fresh_end_to_end";
    result["schema_version"] = "lia-native-complete-1";
    result["complete_alignment"] = true;
    result["runtime"] = "C++17; no Python runtime or subprocess";
    result["method"] = "LIA1.0.0";
    result["algorithm_frozen"] = true;
    result["search_policy"] = "Original discovery and phase refinement followed by a "
                              "shared-boundary locus graph with explicit unpaired structural edges";
    if (independent) {
        result["algorithm_variant"] = "independent-novel-evidence-v1";
        result["quality_guard"] = post.audit.at("quality_guard");
        result["search_policy"] = "Original search budgets; added independent Markov1 evidence for "
                                  "newly emitted homology fragments";
        result["limitations"].push("Sequence-only fragment filtering.");
    }
    if (recover) {
        result["algorithm_variant"] = "discovered-recovery-independent-evidence-v2";
        result["candidate_recovery"] = post.audit.at("candidate_recovery");
        result["search_policy"] =
            "Original search budgets; original-rival candidate recovery before discovery; "
            "independent Markov1 evidence on actual free fragments";
        result["limitations"].push("Early append-only recovery changes downstream competition; "
                                   "full-pipeline non-regression requires evaluation.");
    }
    result["lengths"] = Value::object({{"query", q.size()}, {"target", t.size()}});
    result["limitations"].push("Full sequence search.");
    result["limitations"].push("Native counters differ from Python wrapper counters; unused legacy "
                               "diagnostics are omitted.");
    result["search_counts"] = Value::object({{"regional", post.audit.at("regional").at("counts")},
                                             {"coarse", post.audit.at("coarse").at("counts")},
                                             {"gaps", post.audit.at("gaps").at("counts")}});
    if (audit) {
        result["migration_stages"] = post.audit;
    } else {
        for (const auto* key : {"audit", "paired_exchange_audit", "raw_candidates",
                                "pre_reselection", "pre_coding_refinement"})
            erase_field(result, key);
        for (const auto* key :
             {"anchor_guided_rescue", "component_corridor_exchange", "coding_evidence_refinement"})
            erase_field(result[key], "audit");
        erase_field(result["supported_block_graph"], "component_corridor_exchange_evidence");
    }
    if (coding_rescue::enabled) {
        result["algorithm_variant"] = "LIA1.0.0";
        result["limitations"].push(
            "Coding rescue is under small exposed real-case validation; annotation CDS coverage "
            "does not establish exact ancestral coordinate accuracy; no full or hidden benchmark "
            "certification.");
    } else if (cds_discovery::enabled) {
        result["algorithm_variant"] = "LIA1.0.0";
        result["limitations"].push(
            "CDS discovery retains all prior coordinates, including prior errors; protein fragment "
            "scores are heuristic; limited exposed small-case validation.");
    }
    return result;
}
}  // namespace standalone
