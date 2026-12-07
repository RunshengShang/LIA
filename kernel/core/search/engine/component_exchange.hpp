#pragma once
#include <engine/anchor_rescue.hpp>
#include <engine/component_state.hpp>
#include <chrono>

namespace standalone {

struct ComponentConfig {
    i64 minimum_gain = 4;
};
struct ComponentExchange {
    RelationPaths paths, accepted;
    Value audit;
};

// The component stage deliberately preserves the rescue scheduling and gates.
// It shares only immutable alignment results through the optional 8 MiB cache;
// all accepted state changes are scored and committed by the persistent state.
inline ComponentExchange
component_exchange(std::string query, std::string target, const RelationPaths& selected_paths,
                   const rescue::Config& rescue_config = {}, const ComponentConfig& config = {},
                   rescue::FixedAlignmentCache* cache = nullptr, bool independent = false) {
    for (char& c : query)
        c = upper(c);
    for (char& c : target)
        c = upper(c);
    auto selected = pair_set(selected_paths);
    std::unordered_set<i64> used_query, used_target;
    for (const auto& p : selected) {
        if (!used_query.insert(p.q).second)
            throw std::invalid_argument("Baseline is not query capacity one");
        if (!used_target.insert(p.t).second)
            throw std::invalid_argument("Baseline is not target capacity one");
    }
    auto nominated = rescue::nominate(query, target, selected, selected_paths, rescue_config);
    const auto& proposals = nominated.first;
    const i64 target_length = target.size();
    std::string reverse(target.rbegin(), target.rend());
    for (char& c : reverse)
        c = component::complement_base(c);
    component::Pairs protected_pairs;
    for (const auto& a : rescue::anchors(query, target, selected_paths, rescue_config))
        for (i64 q = a.a; q < a.b; ++q) {
            i64 t = a.c + q - a.a;
            protected_pairs.insert({q, a.reverse ? target_length - 1 - t : t, a.reverse ? 1 : 0});
        }
    std::map<std::string, i64> counts{{"anchors", nominated.second},
                                      {"proposed", proposals.size()}};
    auto audit = Value::array();
    ComponentExchange out;
    using Key = std::tuple<i64, i64, i64, i64, bool, std::string>;
    std::set<Key> seen;
    std::unique_ptr<component::State> state;
    quality::Guard novel_evidence(query, target, {});
    i64 calls = 0, accepted_nonpositive_walk = 0, accepted_nonpositive_added = 0;
    const auto started = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < proposals.size(); ++i) {
        const auto& window = proposals[i];
        auto coordinates = rescue::window_coordinates(window);
        auto simple_record = [&](const char* status) {
            return Value::object({{"proposal_index", i},
                                  {"window", coordinates},
                                  {"mode", window.mode},
                                  {"status", status}});
        };
        // Counter lookups do not insert absent zero keys.
        auto count = [&](const char* name) {
            auto it = counts.find(name);
            return it == counts.end() ? i64(0) : it->second;
        };
        if (count("searched") >= rescue_config.max_regions ||
            count("cells") + window.cells > rescue_config.max_cells) {
            ++counts["budget_rejected"];
            auto record = simple_record("budget_rejected");
            record["cells_planned"] = window.cells;
            audit.push(std::move(record));
            continue;
        }
        component::Pairs required;
        for (auto [q, t] : window.boundary)
            required.insert(
                {q, window.reverse ? target_length - 1 - t : t, window.reverse ? 1 : 0});
        const auto& current = state ? state->ordered : selected;
        bool stale = false;
        for (const auto& p : required)
            if (!current.count(p)) {
                stale = true;
                break;
            }
        if (stale) {
            ++counts["stale_fixed_boundary"];
            audit.push(simple_record("stale_fixed_boundary"));
            continue;
        }
        const auto& oriented = window.reverse ? reverse : target;
        auto hit = cache ? cache->align(query, oriented, window)
                         : rescue::fixed_alignment(query, oriented, window);
        ++counts["searched"];
        counts["cells"] += hit.cells;
        auto path = rescue::path(window, hit, target_length);
        if (!path) {
            ++counts["empty"];
            auto record = simple_record("empty");
            record["alignment_score"] = hit.score;
            record["cells"] = hit.cells;
            audit.push(std::move(record));
            continue;
        }
        Key key{path->qs, path->qe, path->ts, path->te, path->reverse, path->cigar};
        if (!seen.insert(key).second) {
            ++counts["duplicate"];
            auto record = simple_record("duplicate");
            record["alignment_score"] = hit.score;
            record["cells"] = hit.cells;
            audit.push(std::move(record));
            continue;
        }
        if (independent) {
            auto decision = novel_evidence.evaluate(*path, [&](i64 q, i64 t, bool reverse) {
                return current.count({q, t, reverse ? 1 : 0}) != 0;
            });
            ++counts["independent_evidence_checked"];
            if (!decision.accepted) {
                ++counts["independent_evidence_rejected"];
                auto record = simple_record("independent_evidence_rejected");
                record["path"] = path_value(*path);
                record["evidence_guard"] = decision.audit();
                audit.push(std::move(record));
                continue;
            }
        }
        auto candidate = pair_set(RelationPaths{*path});
        if (!state)
            state = std::make_unique<component::State>(query, target, selected, protected_pairs,
                                                       rescue_config.max_gap);
        ++calls;
        auto transaction =
            state->evaluate(path->qs, path->qe, candidate, required, config.minimum_gain);
        auto record = component::transaction_record(query, target, transaction, candidate, required,
                                                    coordinates, *path, rescue_config.max_gap);
        record["proposal_index"] = i;
        record["mode"] = window.mode;
        record["alignment_score"] = hit.score;
        record["cells"] = hit.cells;
        ++counts[transaction.status];
        if (transaction.committed) {
            accepted_nonpositive_walk += std::get<bool>(record.at("new_walk_nonpositive").data);
            accepted_nonpositive_added +=
                std::get<bool>(record.at("added_substitution_nonpositive").data);
            out.accepted.push_back(*path);
        }
        audit.push(std::move(record));
    }
    const auto& final_pairs = state ? state->ordered : selected;
    if (state && (state->by_query.size() != final_pairs.size() ||
                  state->by_target.size() != final_pairs.size()))
        throw std::logic_error("Component candidate violates capacity one");
    out.paths = compressed(final_pairs);
    counts["accepted"] = out.accepted.size();
    counts["accepted_new_walk_nonpositive"] = accepted_nonpositive_walk;
    counts["accepted_added_substitution_nonpositive"] = accepted_nonpositive_added;
    counts["pairs_before"] = selected.size();
    counts["pairs_after"] = final_pairs.size();
    counts["added_pairs_net"] = i64(final_pairs.size()) - i64(selected.size());
    out.audit = Value::object(
        {{"parameters", Value::object({{"minimum_gain", config.minimum_gain}})},
         {"rescue_parameters", rescue::config_value(rescue_config)},
         {"counts", count_values(counts)},
         {"audit", std::move(audit)},
         {"seconds",
          std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count()},
         {"inputs", "FASTA sequences and sequence-derived selected alignments only"},
         {"active_rule", "remove_complete_query_interval_plus_exact_external_target_conflicts"},
         {"objective", "The committed state is scored exactly: complete query-interval replacement "
                       "plus exact unprotected outside-query target conflicts, with whole-selected "
                       "affine multiwalk score gain at least four."},
         {"interpretation", "Bounded component exchange; exact unprotected outside-query target "
                            "conflicts may be removed."},
         {"score_backend", "cpp_persistent_incremental_state"},
         {"native_transaction_calls", calls}});
    return out;
}

inline ComponentExchange component_exchange(std::string query, std::string target,
                                            const RelationPaths& selected_paths,
                                            rescue::FixedAlignmentCache* cache,
                                            bool independent = false) {
    return component_exchange(std::move(query), std::move(target), selected_paths, rescue::Config{},
                              ComponentConfig{}, cache, independent);
}

}  // namespace standalone
