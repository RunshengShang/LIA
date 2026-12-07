#pragma once

#include <engine/sparse_copy_certificate.hpp>

namespace standalone {

inline Value sparse_copy_output(const lia_sparse_copy::Match& match, std::size_t query_length,
                                std::size_t target_length, unsigned threads, Timings& timings) {
    const auto path = [](lia_two_block::Block b, std::string id) -> RelationPath {
        return {b.query_start, b.query_end, b.target_start,
                b.target_end,  b.reverse,   std::to_string(b.query_end - b.query_start) + "M",
                std::move(id)};
    };
    RelationPaths primary;
    primary.reserve(match.primary.size());
    for (auto b : match.primary)
        primary.push_back(path(b, "primary-" + std::to_string(primary.size())));
    auto graph_paths = paths_value(primary);
    graph_paths.push(path_value(path(match.copy, "alternative-copy-0")));
    auto graph = Value::object(
        {{"base_alignments", std::move(graph_paths)},
         {"copy_relations",
          Value::array({Value::object({{"block_id", "alternative-copy-0"},
                                       {"status", "sequence_supported_alternate_copy"},
                                       {"pairing", "shared_source_coordinates"}})})},
         {"interpretation",
          "primary matching and independently checked additional copy projection"}});
    return Value::object(
        {{"schema_version", "lia-native-complete-1"},
         {"complete_alignment", true},
         {"algorithm_variant", "LIA1.0.0"},
         {"algorithm_frozen", true},
         {"execution_route", "high_identity_sparse_copy"},
         {"supported_block_graph", std::move(graph)},
         {"selected", selected_value(primary)},
         {"lengths", Value::object({{"query", query_length}, {"target", target_length}})},
         {"threads", threads},
         {"copy_evidence",
          Value::object({{"substitutions", match.substitutions},
                         {"breakpoints_with_tied_sequence_scores", match.ambiguous_breakpoints}})},
         {"timings", timings.value()},
         {"limitations",
          Value::array(
              {"Relative copy placement alone does not determine gain or loss history."})}});
}

}  // namespace standalone
