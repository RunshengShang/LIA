#pragma once
#include <engine/full_pipeline.hpp>
#include <engine/micro_seed.hpp>
#include <alignment/primary_recovery.hpp>

namespace standalone {
inline bool supported_endpoints_enabled = true, micro_tail_trim_enabled = true,
            adjacent_endpoints_enabled = true;
// Reuse the established HOXD refiner and the retained run-anchor criterion.
// Old primary coordinates are all protected; new open flanks pay their own
// score, and long/asymmetric closed gaps are not forced into global alignment.
inline Value extend_supported_endpoints(const std::string& q, const std::string& t,
                                        std::vector<competitive::Point>& current,
                                        Timings& timings) {
    competitive::Stats stats, adjacent;
    if (supported_endpoints_enabled && !current.empty())
        timings.run("supported_endpoints", [&] {
            competitive::Config cfg;
            cfg.max_span = 256;
            cfg.max_imbalance = 64;
            cfg.band = 64;
            cfg.tail = 2048;
            cfg.extension_xdrop = 3400;
            cfg.extension_fixed_band = true;
            cfg.supported_run_anchors = true;
            cfg.supported_all_runs = false;
            cfg.minimum_closed_score = 910;
            cfg.minimum_tail_score = 910;
            cfg.cell_budget = 32000000;
            current = competitive::refine(q, t, current, stats, cfg, current);
            if (stats.removed)
                throw std::logic_error(
                    "Supported endpoint recovery removed protected primary pairs");
            if (adjacent_endpoints_enabled) {
                cfg.supported_all_runs = true;
                current = competitive::refine(q, t, current, adjacent, cfg, current);
                if (adjacent.removed)
                    throw std::logic_error("Adjacent recovery removed retained endpoint pairs");
            }
        });
    return Value::object({{"enabled", supported_endpoints_enabled},
                          {"adjacent_runs", adjacent_endpoints_enabled},
                          {"adjacent_added_pairs", adjacent.added},
                          {"adjacent_cells", adjacent.cells},
                          {"adjacent_skipped_no_new_capacity", adjacent.no_new_capacity},
                          {"skipped_no_new_capacity", stats.no_new_capacity},
                          {"anchors", stats.anchors},
                          {"cells", stats.cells},
                          {"bridges", stats.accepted},
                          {"tails", stats.tails},
                          {"added_pairs", stats.added},
                          {"removed_pairs", stats.removed}});
}
inline RelationPath discovered_path(const competitive::Proposal& candidate, std::size_t index) {
    if (candidate.points.empty())
        throw std::logic_error("Empty DNA proposal");
    const auto first = candidate.points.front(), last = candidate.points.back();
    std::string operations;
    operations.reserve(candidate.points.size() + 64);
    auto previous = first;
    bool started = false;
    for (auto point : candidate.points) {
        if (point.reverse != first.reverse)
            throw std::logic_error("Mixed DNA proposal strand");
        if (started) {
            const int dq = point.q - previous.q - 1,
                      dt = (point.reverse ? previous.t - point.t : point.t - previous.t) - 1;
            if (dq < 0 || dt < 0)
                throw std::logic_error("Unordered DNA proposal");
            operations.append(dq, 'I');
            operations.append(dt, 'D');
        }
        operations += 'M';
        previous = point;
        started = true;
    }
    return {first.q,
            last.q + 1,
            std::min(first.t, last.t),
            std::max(first.t, last.t) + 1,
            first.reverse,
            cigar(operations),
            "shared-dna-" + std::to_string(index)};
}

// Combine independent seed sources before a single
// global selection. Refine coding coordinates locally; do not regenerate whole
// nucleotide candidate pools after a representative has already been selected.
// This changes inference and must pass quality gates, not just output diffs.
// Deterministic, position-independent sequence sketch. It only nominates
// a cheap DNA-only attempt; the actual selected alignment must pass separately.
inline bool close_sketch(const std::string& q, const std::string& t) {
    auto sketch = [](const std::string& seq) {
        std::unordered_set<std::uint64_t> result;
        std::uint64_t f = 0, r = 0;
        int n = 0;
        constexpr std::uint64_t mask = (std::uint64_t(1) << 30) - 1;
        for (char c : seq) {
            int b = base(c);
            if (b < 0) {
                f = r = 0;
                n = 0;
                continue;
            }
            f = ((f << 2) | b) & mask;
            r = (r >> 2) | (std::uint64_t(3 - b) << 28);
            if (++n < 15)
                continue;
            auto key = std::min(f, r);
            auto h = key + 0x9e3779b97f4a7c15ULL;
            h = (h ^ (h >> 30)) * 0xbf58476d1ce4e5b9ULL;
            h = (h ^ (h >> 27)) * 0x94d049bb133111ebULL;
            h ^= h >> 31;
            if ((h & 255) == 0)
                result.insert(key);
        }
        return result;
    };
    const auto a = sketch(q), b = sketch(t);
    const auto& small = a.size() < b.size() ? a : b;
    const auto& big = a.size() < b.size() ? b : a;
    if (small.size() < 32)
        return false;
    std::size_t same = 0;
    for (auto key : small)
        same += big.count(key);
    return same * 100 >= small.size() * 60;
}
inline const bool reuse_early_completeness = std::getenv("LIA_NO_EXACT_PIPELINE") == nullptr;
struct DnaCompleteness {
    std::size_t paired, matched, valid_shorter;
    bool meets(std::size_t per_thousand) const {
        return paired * 1000 >= valid_shorter * per_thousand && matched * 100 >= paired * 95;
    }
};
inline DnaCompleteness measure_dna_completeness(const std::string& q, const std::string& t,
                                                const RelationPaths& paths) {
    std::size_t paired = 0, matched = 0;
    std::vector<bool> usedq(q.size()), usedt(t.size());
    for (const auto& p : paths)
        dna::runs(p, [&](i64 x, i64 v, i64 n, char op) {
            if (op == 'I' || op == 'D')
                return;
            for (i64 i = 0; i < n; ++i) {
                const auto y = p.reverse ? -v - 1 - i : v + i;
                if (usedq[x + i] || usedt[y])
                    throw std::logic_error("Early capacity violation");
                usedq[x + i] = usedt[y] = true;
                ++paired;
                const char a = q[x + i], b = p.reverse ? complement(t[y]) : t[y];
                matched += base(a) >= 0 && a == b;
            }
        });
    const auto nq = std::count_if(q.begin(), q.end(), [](char c) { return base(c) >= 0; }),
               nt = std::count_if(t.begin(), t.end(), [](char c) { return base(c) >= 0; });
    return {paired, matched, std::size_t(std::min(nq, nt))};
}
inline bool complete_dna(const std::string& q, const std::string& t, const RelationPaths& paths,
                         std::size_t per_thousand = 995) {
    return measure_dna_completeness(q, t, paths).meets(per_thousand);
}
// Dense conflict certificate for already discovered, independently supported
// DNA paths. Duplicate observations of the same pair are counted only once.
// Any competing coordinate returns control to the established selector.
inline std::optional<RelationPaths> consistent_dna(const std::string& q, const std::string& t,
                                                   const RelationPaths& raw) {
    std::vector<i64> byq(q.size(), -1), byt(t.size(), -1);
    std::vector<bool> strand(q.size());
    lia_native::GammaCache gamma;
    for (const auto& p : raw) {
        auto ev = lia_native::score_evidence(q, t, evidence_path(p), gamma);
        if (!ev.valid || ev.weighted < std::log(100.))
            continue;
        bool valid = true;
        dna::runs(p, [&](i64 x, i64 v, i64 n, char op) {
            if (op == 'I' || op == 'D')
                return;
            for (i64 i = 0; i < n; ++i) {
                i64 y = p.reverse ? -v - 1 - i : v + i;
                if ((byq[x + i] >= 0 && (byq[x + i] != y || strand[x + i] != p.reverse)) ||
                    (byt[y] >= 0 && byt[y] != x + i)) {
                    valid = false;
                    continue;
                }
                byq[x + i] = y;
                byt[y] = x + i;
                strand[x + i] = p.reverse;
            }
        });
        if (!valid)
            return std::nullopt;
    }
    std::vector<Pair> pairs;
    for (std::size_t x = 0; x < byq.size(); ++x)
        if (byq[x] >= 0)
            pairs.push_back({i64(x), byq[x], strand[x] ? 1 : 0});
    return compressed(pairs);
}

inline Value finish_early(const std::string& q, const std::string& t, RelationPaths paths,
                          Timings& timings, bool audit, unsigned threads) {
    auto current = competitive_points(paths);
    if (endpoint_recovery::ends_enabled || endpoint_recovery::micro_enabled) {
        endpoint_recovery::Result end;
        timings.run("endpoint_recovery", [&] { end = endpoint_recovery::refine(q, t, current); });
        current = std::move(end.pairs);
    }
    if (!std::is_sorted(current.begin(), current.end()))
        std::sort(current.begin(), current.end());
    if (coordinate_refine::enabled) {
        coding_rescue::Result r;
        timings.run("coordinate_refinement", [&] {
            r = coordinate_refine::refine(q, t, current, [&] {
                coordinate_refine::Config cfg;
                cfg.threads = threads;
                return cfg;
            }());
        });
        current = std::move(r.pairs);
    }
    auto endpoint_counts = extend_supported_endpoints(q, t, current, timings);
    paths = competitive_paths(current);
    paths = compact_output(paths);
    return Value::object(
        {{"schema_version", "lia-native-complete-1"},
         {"complete_alignment", true},
         {"algorithm_variant", "LIA1.0.0"},
         {"algorithm_frozen", true},
         {"execution_route", "high_identity_capacity_one_DNA"},
         {"supported_endpoints", std::move(endpoint_counts)},
         {"selected", selected_value(paths)},
         {"supported_block_graph", Value::object({{"base_alignments", paths_value(paths)}})},
         {"lengths", Value::object({{"query", q.size()}, {"target", t.size()}})},
         {"threads", threads},
         {"timings", timings.value()},
         {"limitations", Value::array({"Sequence-only alignment."})}});
}

// The original raw pool still enters the all-rival novelty competition.
// Afterwards keep only columns supported by the maximum HOXD subpath of
// their source. A strong coding island cannot subsidize an arbitrary tail.
inline RelationPaths trim_micro_tails(const std::string& q, const std::string& t,
                                      const RelationPaths& raw, const RelationPaths& novel) {
    if (!micro_tail_trim_enabled)
        return novel;
    std::set<Pair> supported;
    for (const auto& p : raw) {
        const auto cs = lia_native::columns(evidence_path(p));
        long long current = 0, best = 0;
        std::size_t start = 0, lo = 0, hi = 0;
        char previous = 0;
        for (std::size_t i = 0; i < cs.size(); ++i) {
            const auto& c = cs[i];
            const bool paired = lia_native::paired(c.op);
            if (paired)
                current +=
                    competitive::substitution(q[c.q], p.reverse ? complement(t[c.t]) : t[c.t]);
            else
                current -= 30 + (previous == c.op ? 0 : 400);
            if (paired && current > best) {
                best = current;
                lo = start;
                hi = i + 1;
            }
            if (current <= 0) {
                current = 0;
                start = i + 1;
            }
            previous = c.op;
        }
        for (std::size_t i = lo; i < hi; ++i)
            if (lia_native::paired(cs[i].op))
                supported.insert({cs[i].q, cs[i].t, p.reverse ? 1 : 0});
    }
    RelationPaths out;
    for (const auto& p : novel) {
        auto parts = coherent_fast_detail::masked_parts(
            p, [&](i64 x, i64 y) { return supported.count({x, y, p.reverse ? 1 : 0}) > 0; });
        out.insert(out.end(), parts.begin(), parts.end());
    }
    return out;
}

inline RelationPaths supported_novel_sources(const std::string& q, const std::string& t,
                                             const RelationPaths& old, const RelationPaths& raw,
                                             bool continuous, bool audit) {
    auto novel = novel_gate(q, t, old, raw, continuous, nullptr, audit);
    RelationPaths supported;
    lia_native::GammaCache gamma;
    for (const auto& path : raw) {
        auto e = lia_native::score_evidence(q, t, evidence_path(path), gamma);
        if (e.valid && e.weighted >= std::log(100.))
            supported.push_back(path);
    }
    auto certified = pair_set(supported);
    RelationPaths parts;
    for (const auto& path : novel) {
        auto kept = coherent_fast_detail::masked_parts(
            path, [&](i64 x, i64 y) { return certified.count({x, y, path.reverse ? 1 : 0}) > 0; });
        parts.insert(parts.end(), kept.begin(), kept.end());
    }
    return context_filter(q, t, old, parts);
}

inline Value finish_fast(const std::string& q, const std::string& t, const Selection& core,
                         const std::vector<TerminalPath>& sensitive,
                         const std::vector<TerminalPath>& near,
                         const std::vector<competitive::Proposal>& discovered,
                         const RelationPaths& dna_paths, const collinear::Result* deferred,
                         Timings& timings, bool audit, unsigned threads) {
    RelationPaths baseline = core.representative.paths;
    FrozenSelection retained(baseline);
    SearchResult micro;
    RelationPaths micro_additions;
    timings.run("short_seed_gaps", [&] { micro = micro_seed_search(q, t, baseline, threads); });
    timings.run("short_seed_evidence", [&] {
        auto novel = novel_gate(q, t, baseline, micro.raw, true, nullptr, audit);
        micro_additions = context_filter(q, t, baseline, trim_micro_tails(q, t, micro.raw, novel));
        baseline = retained.append(micro_additions);
    });
    SearchResult gaps;
    RelationPaths accepted, seeded;
    timings.run("unexplained_gaps", [&] { gaps = gap_search(q, t, baseline, threads); });
    timings.run("gap_evidence", [&] {
        // Novelty still competes against every raw rival. A whole-source
        // Markov certificate then masks additions; never remove rivals first.
        auto novel = novel_gate(q, t, baseline, gaps.raw, false, nullptr, audit);
        RelationPaths supported;
        lia_native::GammaCache gamma;
        for (const auto& path : gaps.raw) {
            auto e = lia_native::score_evidence(q, t, evidence_path(path), gamma);
            if (e.valid && e.weighted >= std::log(100.))
                supported.push_back(path);
        }
        auto certified = pair_set(supported);
        RelationPaths parts;
        for (const auto& path : novel) {
            auto kept = coherent_fast_detail::masked_parts(path, [&](i64 x, i64 y) {
                return certified.count({x, y, path.reverse ? 1 : 0}) > 0;
            });
            parts.insert(parts.end(), kept.begin(), kept.end());
        }
        accepted = context_filter(q, t, baseline, parts);
        seeded = retained.append(accepted);
    });
    auto pool = core.paths;
    pool.insert(pool.end(), micro.raw.begin(), micro.raw.end());
    pool.insert(pool.end(), dna_paths.begin(), dna_paths.end());
    pool.insert(pool.end(), gaps.raw.begin(), gaps.raw.end());
    // finish_fast consumes typed paths/counts; its audit snapshots are separate.
    const bool materialize_handoff_details = std::getenv("LIA_NO_COMPACT_HANDOFF") != nullptr;
    CoherentExact coherent;
    timings.run("exact_recovery", [&] {
        coherent = coherent_exact_fast(q, t, seeded, pool, CoherentConfig{}, true,
                                       materialize_handoff_details);
    });
    rescue::FixedAlignmentCache fixed;
    AnchorRescue rescued;
    // The earlier DNA/gap searches already investigated the original anchors.
    // Repeat costly independent-anchor rescue only after exact recovery creates
    // at least one substantial new block.
    const auto& ec = coherent.audit.at("counts");
    const auto new_pairs = std::get<std::int64_t>(ec.at("added_pairs").data) -
                           std::get<std::int64_t>(ec.at("removed_pairs").data);
    if (new_pairs >= 64)
        timings.run("anchor_rescue", [&] {
            rescued = anchor_rescue(q, t, coherent.paths, &fixed, rescue::Config{}, true);
        });
    else {
        rescued.paths = coherent.paths;
        rescued.audit =
            Value::object({{"counts", Value::object({{"skipped_no_substantial_new_exact_block", 1},
                                                     {"added_pairs", 0},
                                                     {"removed_pairs", 0}})}});
    }

    PhaseResult phase;
    timings.run("phase_polish", [&] {
        phase = phase_polish(q, t, rescued.paths, sensitive, near, PhaseConfig{},
                             materialize_handoff_details);
    });
    Value result = Value::object();
    if (audit) {
        result["gap_raw"] = paths_value(gaps.raw);
        result["gap_accepted"] = paths_value(accepted);
        result["short_seed_raw"] = paths_value(micro.raw);
        result["short_seed_accepted"] = paths_value(micro_additions);
        result["pre_gap"] = selected_value(baseline);
        result["pre_exact"] = selected_value(seeded);
        result["pre_anchor"] = selected_value(coherent.paths);
        result["pre_phase"] = selected_value(rescued.paths);
    }
    if (audit)
        result["pre_locus"] = selected_value(phase.paths);
    auto current = competitive_points(phase.paths);
    auto accept = [&](std::vector<competitive::Point>&& next) {
        current = std::move(next);
        if (!std::is_sorted(current.begin(), current.end()))
            std::sort(current.begin(), current.end());
    };
    auto snapshot = [&](const char* name) {
        if (audit)
            result[name] = selected_value(competitive_paths(current));
    };
    auto keep = [&](const char* name, const auto& counts) {
        auto v = Value::object();
        for (auto& [k, n] : counts)
            v[k] = n;
        result[name] = std::move(v);
    };
    locus_graph::Result locus;
    timings.run("locus_graph_reused", [&] {
        locus_graph::Config cfg;
        cfg.threads = threads;
        locus = locus_graph::refine(q, t, current, {}, cfg, &discovered);
    });
    accept(std::move(locus.pairs));
    keep("locus_graph", locus.counts);
    snapshot("pre_endpoint");
    if (endpoint_recovery::ends_enabled || endpoint_recovery::micro_enabled) {
        endpoint_recovery::Result r;
        timings.run("endpoint_recovery", [&] { r = endpoint_recovery::refine(q, t, current); });
        accept(std::move(r.pairs));
        keep("endpoint_recovery", r.counts);
    }
    std::vector<coding_rescue::Candidate> proposals;
    coding_rescue::ProposalChecks proposal_checks;
    auto* checks = coding_rescue::reuse_candidate_evidence() ? &proposal_checks : nullptr;
    if (coding_rescue::enabled) {
        coding_rescue::Result r;
        timings.run("coding_rescue", [&] {
            coding_rescue::Config cfg;
            cfg.threads = threads;
            r = coding_rescue::refine(q, t, current, cfg, &proposals, checks);
        });
        accept(std::move(r.pairs));
        keep("coding_rescue", r.counts);
        if (coding_augment::enabled) {
            coding_rescue::Result next;
            timings.run("coding_augmentation",
                        [&] { next = coding_augment::refine(q, t, current, &proposals, checks); });
            accept(std::move(next.pairs));
            keep("coding_augmentation", next.counts);
        }
        if (coding_paths::enabled) {
            coding_rescue::Result next;
            timings.run("coding_paths",
                        [&] { next = coding_paths::refine(q, t, current, proposals, checks); });
            accept(std::move(next.pairs));
            keep("coding_paths", next.counts);
        }
    }
    snapshot("pre_splice");
    if (anchored_coding::enabled) {
        coding_rescue::Result r;
        timings.run("splice_recovery", [&] { r = anchored_coding::refine(q, t, current); });
        accept(std::move(r.pairs));
        keep("splice_recovery", r.counts);
    }
    if (coordinate_refine::enabled) {
        coding_rescue::Result r;
        timings.run("coordinate_refinement", [&] {
            r = coordinate_refine::refine(q, t, current, [&] {
                coordinate_refine::Config cfg;
                cfg.threads = threads;
                return cfg;
            }());
        });
        accept(std::move(r.pairs));
        keep("coordinate_refinement", r.counts);
    }
    result["supported_endpoints"] = extend_supported_endpoints(q, t, current, timings);
    phase.paths = competitive_paths(current);
    result["schema_version"] = "lia-native-complete-1";
    result["complete_alignment"] = true;
    result["algorithm_variant"] = "LIA1.0.0";
    result["algorithm_frozen"] = true;
    phase.paths = compact_output(phase.paths);
    if (deferred)
        timings.run("free_interval_recovery", [&] {
            result["recovered_pairs"] = recover_primary(q, t, phase.paths, deferred, true);
        });
    RelationPaths uncertain;
    if (deferred)
        timings.run("codon_windows", [&] { repair_coding_windows(q, t, phase.paths); });
    if (deferred)
        timings.run("translated_tips", [&] {
            result["translated_tip_pairs"] = recover_peptide_tips(q, t, phase.paths);
        });
    if (deferred)
        timings.run("coding_domains", [&] { coding_domains(q, t, phase.paths); });
    if (deferred) {
        separate_isolated_repeats(q, t, phase.paths, uncertain);
    }
    const auto repeat_count = uncertain.size();
    if (deferred)
        separate_composition_background(q, t, phase.paths, uncertain);
    result["micro_tail_trim_enabled"] = micro_tail_trim_enabled;
    result["short_seed_search"] = count_values(micro.counts);
    result["anchor_rescue_counts"] = rescued.audit.at("counts");
    result["exact_recovery_counts"] = coherent.audit.at("counts");
    result["selected"] = selected_value(phase.paths);
    result["supported_block_graph"] = Value::object(
        {{"base_alignments", paths_value(phase.paths)},
         {"interpretation", "primary homology blocks; no unvalidated candidate union"}});
    result["lengths"] = Value::object({{"query", q.size()}, {"target", t.size()}});
    result["threads"] = threads;
    result["limitations"] =
        Value::array({"Sequence-only evidence is not proof of ancestry or orthology."});
    auto& graph = result["supported_block_graph"];
    append_values(graph["base_alignments"], paths_value(uncertain));
    graph["unresolved_repeat_blocks"] = repeat_count;
    graph["composition_alternatives"] = uncertain.size() - repeat_count;
    graph["interpretation"] = "Primary homology blocks and uncertain sequence alternatives";
    if (audit)
        result["core"] = selection_value(core);
    result["timings"] = timings.value();
    return result;
}
}  // namespace standalone
