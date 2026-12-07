#pragma once
#include <engine/upper.hpp>
namespace standalone {
struct Selection {
    RelationPaths paths;
    Order order;
    Graph graph;
    Representative representative;
};
inline Selection select_initial(const std::string& q, const std::string& t, RelationPaths paths,
                                bool capture_audit = true) {
    Selection s;
    s.paths = std::move(paths);
    s.order =
        rank_order(s.paths, capture_audit, &q, &t, std::getenv("LIA_NO_SOURCE_WEIGHTING") ? 0 : 2);
    s.graph = build_graph(q, t, s.paths, s.order, capture_audit);
    s.representative = select_representative(s.paths, s.order, s.graph, capture_audit);
    return s;
}
inline Value selection_value(const Selection& s) {
    return Value::object({{"order", s.order.audit},
                          {"graph", s.graph.audit},
                          {"representative", s.representative.audit}});
}
inline void reselect(const std::string& q, const std::string& t, Selection& s,
                     RelationPaths expanded, Value& audit, bool guard = true,
                     bool capture_audit = true) {
    audit["selection_update"] = "unchanged_no_extensions";
    if (expanded.size() > s.paths.size()) {
        auto order = rank_order(expanded, capture_audit);
        audit["proposed_order_status"] = order.status;
        if (order.status == "completed") {
            auto graph = build_graph(q, t, expanded, order, capture_audit);
            audit["proposed_graph_status"] = graph.status;
            if (guard && s.graph.status == "completed" && graph.status != "completed")
                audit["selection_update"] = "fallback_original_selection_graph_budget";
            else {
                s.order = std::move(order);
                s.graph = std::move(graph);
                s.representative = select_representative(expanded, s.order, s.graph, capture_audit);
                audit["selection_update"] = "recomputed_on_expanded_candidates";
            }
        } else
            audit["selection_update"] = "fallback_original_selection_rank_budget";
    }
    audit["selection_graph_path_count"] = s.graph.scores.size();
    s.paths = std::move(expanded);
}
}  // namespace standalone
