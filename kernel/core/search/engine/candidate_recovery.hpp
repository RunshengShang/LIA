#pragma once
// Restore independently supported free relations already discovered in the candidate pool.
#include <engine/regional.hpp>

namespace standalone {
struct CandidateRecovery {
    RelationPaths paths, accepted;
    Value audit;
};
inline bool recovery_capacity(const std::set<Pair>& pairs) {
    std::unordered_set<i64> q, t;
    for (auto p : pairs)
        if (!q.insert(p.q).second || !t.insert(p.t).second)
            return false;
    return true;
}
inline CandidateRecovery recover_discovered(const std::string& q, const std::string& t,
                                            const RelationPaths& old,
                                            const RelationPaths& candidates,
                                            bool capture_audit = true) {
    for (const auto& p : old)
        quality::validate_path(p, q.size(), t.size());
    for (const auto& p : candidates)
        quality::validate_path(p, q.size(), t.size());
    const auto before = pair_set(old);
    if (!recovery_capacity(before))
        throw std::invalid_argument("Recovery baseline is not capacity one");
    const auto raw = deduplicate(candidates);
    std::vector<lia_native::Path> old_paths, raw_paths;
    for (const auto& p : old)
        old_paths.push_back(evidence_path(p));
    for (const auto& p : raw)
        raw_paths.push_back(evidence_path(p));
    // Exactly the original continuous native novel_gate kernel and parameters,
    // including every competing raw path. Keep source indices for provenance.
    const double match = std::log(4 * .65), mismatch = std::log(4 * .35 / 3);
    const double threshold = std::log(double(2 * q.size() * t.size()));
    auto hits = lia_native::discover_novel(q, t, old_paths, raw_paths, true, match, mismatch,
                                           threshold, std::log(2.), std::log(16.));
    RelationPaths proposed;
    std::map<std::string, std::size_t> source_by_id;
    auto discovery = Value::array();
    for (const auto& hit : hits) {
        for (std::size_t j = 0; j < hit.parts.size(); ++j) {
            const auto& p = hit.parts[j];
            auto id =
                "recovered-source-" + std::to_string(hit.source) + "-part-" + std::to_string(j);
            source_by_id.emplace(id, hit.source);
            proposed.push_back({p.qs, p.qe, p.ts, p.te, p.reverse, p.cigar, std::move(id)});
        }
        if (capture_audit)
            discovery.push(Value::object(
                {{"source_index", hit.source},
                 {"source", path_value(raw[hit.source])},
                 {"novel_score", hit.score},
                 {"rival_score", std::isfinite(hit.rival) ? Value(hit.rival) : Value(nullptr)},
                 {"proposed_fragments", hit.parts.size()}}));
    }
    // This existing gate clips to the ACTUAL still-free paired coordinates in
    // original order, preserves internal I/D, scores each surviving fragment,
    // and only then reserves its paired coordinates for the next candidate.
    CandidateRecovery out;
    Value qualification;
    out.accepted = qualify_novel(q, t, old, proposed, qualification, capture_audit);
    out.accepted = deduplicate(out.accepted);
    const auto addition = pair_set(out.accepted);
    if (!recovery_capacity(addition))
        throw std::logic_error("Recovery additions conflict");
    std::unordered_set<i64> usedq, usedt;
    for (auto p : before) {
        usedq.insert(p.q);
        usedt.insert(p.t);
    }
    for (auto p : addition)
        if (!usedq.insert(p.q).second || !usedt.insert(p.t).second)
            throw std::logic_error("Recovery would overwrite an existing paired coordinate");
    out.paths = frozen_append(old, out.accepted);
    const auto after = pair_set(out.paths);
    if (after.size() != before.size() + addition.size() || !recovery_capacity(after))
        throw std::logic_error("Recovery capacity compression changed accepted relations");
    for (auto p : before)
        if (!after.count(p))
            throw std::logic_error("Recovery lost an old relation");
    for (auto p : addition)
        if (!after.count(p))
            throw std::logic_error("Recovery lost an accepted relation");
    std::set<std::size_t> recovered_sources;
    for (const auto& p : out.accepted)
        recovered_sources.insert(source_by_id.at(p.id));
    out.audit = Value::object(
        {{"schema_version", "discovered-free-relation-recovery-1"},
         {"algorithm_change", true},
         {"old_pairs_preserved", true},
         {"capacity_one", true},
         {"policy", "original-order continuous native novelty with all rivals, followed by "
                    "actual-capacity-sliced independent Markov1 evidence; append only"},
         {"parameters", Value::object({{"continuous", true},
                                       {"match_log_score", match},
                                       {"mismatch_log_score", mismatch},
                                       {"novelty_threshold", threshold},
                                       {"rival_margin", std::log(2.)},
                                       {"excursion_deficit", std::log(16.)},
                                       {"minimum_fragment_log_evidence", std::log(100.)}})},
         {"counts", Value::object({{"input_sources", candidates.size()},
                                   {"deduplicated_sources", raw.size()},
                                   {"rival_qualified_sources", hits.size()},
                                   {"proposed_fragments", proposed.size()},
                                   {"recovered_sources", recovered_sources.size()},
                                   {"accepted_fragments", out.accepted.size()},
                                   {"pairs_before", before.size()},
                                   {"added_pairs", addition.size()},
                                   {"removed_pairs", 0},
                                   {"pairs_after", after.size()}})}});
    out.audit["fragment_evidence"] = std::move(qualification);
    if (capture_audit) {
        out.audit["discovery"] = std::move(discovery);
        out.audit["recovered_source_indices"] = values(recovered_sources);
    }
    return out;
}
}  // namespace standalone
