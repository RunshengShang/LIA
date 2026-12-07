#pragma once

// Included from chromosome.hpp inside standalone::chromosome. The fixed-row kernel handles end extensions.
#include <engine/close_edge_extend.hpp>
#include <engine/fixed_row_ends.hpp>

namespace fixed_extension {

inline Value apply(RelationPaths& paths, const std::string& q, const std::string& t,
                   const std::string& rc, const SeedViews& masks) {
    const size_t rows_before = paths.size();
    size_t proposed_forward = 0, proposed_reverse = 0;
    size_t accepted_forward = 0, accepted_reverse = 0;
    std::vector<uint64_t> query_spans;
    query_spans.reserve(paths.size());
    for (const auto& row : paths) {
        query_spans.push_back(static_cast<uint64_t>(row.qe - row.qs));
        if (row.reverse)
            proposed_reverse += 2;
        else
            proposed_forward += 2;
    }

    // The fixed extension policy uses affine growth
    // from original selected rows, followed by bounded ungapped tips.
    fixed_row_ends::extend(paths, q, t, rc, masks, 2);

    if (paths.size() != query_spans.size())
        throw std::logic_error("fixed-row endpoint kernel changed row count");
    for (size_t i = 0; i < paths.size(); ++i) {
        const auto& row = paths[i];
        if (static_cast<uint64_t>(row.qe - row.qs) > query_spans[i]) {
            if (row.reverse)
                ++accepted_reverse;
            else
                ++accepted_forward;
        }
    }
    return Value::object({{"stage", "fixed_after_selection"},
                          {"policy", 2},
                          {"input_rows", rows_before},
                          {"output_rows", paths.size()},
                          {"proposals_forward", proposed_forward},
                          {"proposals_reverse", proposed_reverse},
                          {"accepted_forward", accepted_forward},
                          {"accepted_reverse", accepted_reverse},
                          {"proposal_unit", "row_ends"},
                          {"accepted_unit", "changed_rows"}});
}

}  // namespace fixed_extension
