#pragma once

#include <engine/two_block_certificate.hpp>

namespace standalone {

inline Value two_block_output(const lia_two_block::Match& match, std::size_t query_length,
                              std::size_t target_length, unsigned threads, Timings& timings) {
    RelationPaths paths;
    for (const auto& block : match.blocks) {
        paths.push_back({block.query_start, block.query_end, block.target_start, block.target_end,
                         block.reverse, std::to_string(block.query_end - block.query_start) + "M",
                         "primary-" + std::to_string(paths.size())});
    }
    auto graph = Value::object({{"base_alignments", paths_value(paths)}});
    auto result = Value::object(
        {{"schema_version", "lia-native-complete-1"},
         {"complete_alignment", true},
         {"algorithm_variant", "LIA1.0.0"},
         {"algorithm_frozen", true},
         {"execution_route", "high_identity_two_block"},
         {"supported_block_graph", std::move(graph)},
         {"selected", selected_value(paths)},
         {"lengths", Value::object({{"query", query_length}, {"target", target_length}})},
         {"threads", threads},
         {"two_block_evidence",
          Value::object({{"substitutions", match.substitutions},
                         {"equal_score_breakpoint_width", match.breakpoint_width}})},
         {"limitations", Value::array({"Sequence-only alignment."})}});
    result["timings"] = timings.value();
    return result;
}

}  // namespace standalone
