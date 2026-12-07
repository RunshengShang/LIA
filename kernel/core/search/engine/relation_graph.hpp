#pragma once
#include <engine/relation_order.hpp>

namespace standalone {
using SourceInterval = std::tuple<i64, i64, i64>;
struct SourceCounts {
    i64 calls = 0, nodes = 0, hits = 0;
};
struct IntervalSources {
    i64 center;
    std::vector<SourceInterval> by_start, by_end;
    std::unique_ptr<IntervalSources> left, right;
    explicit IntervalSources(const std::vector<SourceInterval>& input) {
        center = std::get<0>(input[input.size() / 2]);
        std::vector<SourceInterval> l, r;
        for (auto row : input) {
            auto [a, b, i] = row;
            if (b <= center)
                l.push_back(row);
            else if (a > center)
                r.push_back(row);
            else
                by_start.push_back(row);
        }
        by_end = by_start;
        std::stable_sort(by_end.begin(), by_end.end(),
                         [](auto a, auto b) { return std::get<1>(a) < std::get<1>(b); });
        if (!l.empty())
            left = std::make_unique<IntervalSources>(l);
        if (!r.empty())
            right = std::make_unique<IntervalSources>(r);
    }
    void query(i64 a, i64 b, SourceCounts& counts, std::vector<SourceInterval>& out) const {
        ++counts.nodes;
        if (b <= center) {
            for (auto row : by_start) {
                if (std::get<0>(row) >= b)
                    break;
                out.push_back(row);
            }
            if (left)
                left->query(a, b, counts, out);
        } else if (a > center) {
            auto first = std::upper_bound(by_end.begin(), by_end.end(), a,
                                          [](i64 a, auto row) { return a < std::get<1>(row); });
            out.insert(out.end(), first, by_end.end());
            if (right)
                right->query(a, b, counts, out);
        } else {
            out.insert(out.end(), by_start.begin(), by_start.end());
            if (left)
                left->query(a, b, counts, out);
            if (right)
                right->query(a, b, counts, out);
        }
    }
};
struct Branch {
    std::string kind;
    bool supported = false;
    std::vector<i64> qualified;
    Value audit = Value::object();
};
struct Graph {
    std::vector<lia_native::Evidence> scores;
    std::vector<Branch> branches;
    std::string status;
    Value audit = Value::object();
};
inline std::pair<i64, i64> target_at(const RelationPath& p, i64 a, i64 b) {
    return p.reverse ? std::make_pair(p.te - b + p.qs, p.te - a + p.qs)
                     : std::make_pair(p.ts + a - p.qs, p.ts + b - p.qs);
}
inline std::pair<i64, i64> query_at(const RelationPath& p, i64 a, i64 b) {
    return p.reverse ? std::make_pair(p.qs + p.te - b, p.qs + p.te - a)
                     : std::make_pair(p.qs + a - p.ts, p.qs + b - p.ts);
}
inline Graph build_graph(const std::string& query, const std::string& target,
                         const RelationPaths& paths, const Order& order,
                         bool capture_audit = true) {
    Graph out;
    lia_native::GammaCache gamma;
    auto originals = Value::array();
    for (std::size_t i = 0; i < paths.size(); ++i) {
        auto score = lia_native::score_evidence(query, target, evidence_path(paths[i]), gamma);
        out.scores.push_back(score);
        if (capture_audit)
            originals.push(Value::object({{"path_index", i},
                                          {"path", path_value(paths[i])},
                                          {"sequence_evidence", evidence_value(score)}}));
    }
    out.audit = Value::object(
        {{"schema_version", "structural-relation-graph-prototype-2"},
         {"original_paths", std::move(originals)},
         {"original_path_count", paths.size()},
         {"dropped_original_paths", 0},
         {"sv_calls", Value::array()},
         {"branches", Value::array()},
         {"copy_relations", Value::array()},
         {"interpretation", "candidate_branch_topology_not_orthology_or_event_probability"}});
    if (order.status != "completed") {
        out.status = "unresolved_backbone_not_ranked";
        out.audit["status"] = out.status;
        out.audit["reason"] = order.status;
        return out;
    }
    const bool macro = order.reverse;
    const i64 nt = target.size();
    auto taxis = [&](const RelationPath& p) {
        return macro ? std::make_pair(nt - p.te, nt - p.ts) : std::make_pair(p.ts, p.te);
    };
    auto positive = [&](i64 i) {
        return out.scores[i].valid && out.scores[i].weighted >= std::log(100.);
    };
    RelationPaths raw;
    for (auto& p : order.paths)
        if (p.reverse == macro)
            raw.push_back(p);
    std::stable_sort(raw.begin(), raw.end(),
                     [](auto& a, auto& b) { return std::tie(a.qs, a.qe) < std::tie(b.qs, b.qe); });
    std::vector<i64> raw_ends;
    for (auto& p : raw)
        raw_ends.push_back(p.qe);
    const auto& canonical = order.canonical;
    const auto& runs = canonical.paths;
    std::vector<RelationPaths> source_runs;
    using Line = std::pair<bool, i64>;
    std::map<Line, std::vector<SourceInterval>> intervals;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        source_runs.push_back(dna::paired_segments(paths[i]));
        for (auto& p : source_runs.back())
            intervals[{p.reverse, diagonal(p)}].push_back({p.qs, p.qe, i});
    }
    std::map<Line, std::unique_ptr<IntervalSources>> trees;
    for (auto& [key, rows] : intervals) {
        std::sort(rows.begin(), rows.end());
        trees.emplace(key, std::make_unique<IntervalSources>(rows));
    }
    SourceCounts source_counts;
    auto hits = [&](const RelationPath& p, i64 a, i64 b) {
        ++source_counts.calls;
        std::vector<SourceInterval> rows;
        auto found = trees.find({p.reverse, diagonal(p)});
        if (found != trees.end())
            found->second->query(a, b, source_counts, rows);
        source_counts.hits += rows.size();
        return rows;
    };
    auto sources = [&](const RelationPath& p, i64 a, i64 b) {
        std::set<i64> ids;
        for (auto [s, e, i] : hits(p, a, b))
            ids.insert(i);
        return std::vector<i64>(ids.begin(), ids.end());
    };
    RelationPaths scaffold;
    std::vector<i64> raw_indices, starts, ends, tstarts, tends;
    for (std::size_t ri = 0; ri < raw.size(); ++ri) {
        const auto& p = raw[ri];
        dna::Spans spans;
        for (auto [a, b, i] : hits(p, p.qs, p.qe))
            if (positive(i))
                spans.push_back({std::max(a, p.qs), std::min(b, p.qe)});
        for (auto [a, b] : dna::coalesce(std::move(spans))) {
            auto [ta, tb] = target_at(p, a, b);
            scaffold.push_back({a, b, ta, tb, p.reverse, "", ""});
            raw_indices.push_back(ri);
        }
    }
    for (auto& p : scaffold) {
        starts.push_back(p.qs);
        ends.push_back(p.qe);
        auto [a, b] = taxis(p);
        tstarts.push_back(a);
        tends.push_back(b);
    }
    struct Flank {
        bool supported = false;
        Value audit;
    };
    auto flank = [&](i64 i, bool left) {
        Flank result;
        if (i < 0)
            return result;
        auto& p = scaffold[i];
        auto boundary = sources(p, left ? p.qe - 1 : p.qs, left ? p.qe : p.qs + 1);
        std::vector<i64> supported;
        for (auto j : boundary)
            if (positive(j))
                supported.push_back(j);
        // Both queries run in compact mode as well: their visit counts are part
        // of the bounded search audit, independently of JSON materialization.
        auto whole = sources(p, p.qs, p.qe);
        result.supported = !supported.empty();
        if (capture_audit)
            result.audit = Value::object(
                {{"backbone_fragment_index", raw_indices[i]},
                 {"supported_piece_index", i},
                 {"geometry", geometry_value(p)},
                 {"whole_backbone_fragment_geometry", geometry_value(raw[raw_indices[i]])},
                 {"strand", p.reverse ? "-" : "+"},
                 {"source_original_path_indices", values(whole)},
                 {"boundary_source_original_path_indices", values(boundary)},
                 {"supported_boundary_source_original_path_indices", values(supported)}});
        return result;
    };
    auto brackets = [&](const RelationPath& p) {
        auto [low, high] = taxis(p);
        i64 li = std::min(std::upper_bound(ends.begin(), ends.end(), p.qs) - ends.begin() - 1,
                          std::upper_bound(tends.begin(), tends.end(), low) - tends.begin() - 1),
            ri = std::max(std::lower_bound(starts.begin(), starts.end(), p.qe) - starts.begin(),
                          std::lower_bound(tstarts.begin(), tstarts.end(), high) - tstarts.begin());
        if (ri >= i64(scaffold.size()))
            ri = -1;
        bool compatible = li >= 0 && ri >= 0 && taxis(scaffold[li]).second <= low &&
                          high <= taxis(scaffold[ri]).first;
        return std::make_tuple(li, ri, compatible);
    };
    auto representative_count = [&](const RelationPath& p) {
        auto i = std::upper_bound(raw_ends.begin(), raw_ends.end(), p.qs) - raw_ends.begin();
        dna::Spans spans;
        while (i < i64(raw.size()) && raw[i].qs < p.qe) {
            auto& other = raw[i++];
            if (other.reverse == p.reverse && diagonal(other) == diagonal(p))
                spans.push_back({std::max(p.qs, other.qs), std::min(p.qe, other.qe)});
        }
        return dna::coverage(std::move(spans));
    };
    std::vector<std::set<i64>> canonical_by_source(paths.size());
    for (std::size_t i = 0; i < canonical.sources.size(); ++i)
        for (auto j : canonical.sources[i])
            canonical_by_source[j].insert(i);
    struct Node {
        std::vector<i64> sources;
        RelationPath geometry;
        RelationPaths parts;
        i64 paired;
        bool positive = false;
    };
    std::vector<Node> nodes;
    using Signature = std::vector<std::array<i64, 4>>;
    std::map<Signature, i64> by_signature;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        auto& p = paths[i];
        if (p.reverse == macro || source_runs[i].empty())
            continue;
        auto parts = relation_runs({p}).paths;
        Signature signature;
        for (auto& r : parts)
            signature.push_back({r.reverse, diagonal(r), r.qs, r.qe});
        auto found = by_signature.find(signature);
        if (found != by_signature.end()) {
            nodes[found->second].sources.push_back(i);
            continue;
        }
        by_signature[signature] = nodes.size();
        i64 paired = 0;
        for (auto& r : parts)
            paired += r.qe - r.qs;
        nodes.push_back({{i64(i)}, span(parts), std::move(parts), paired, false});
    }
    struct ReverseGroup {
        i64 li, ri;
        std::vector<i64> nodes;
    };
    std::vector<ReverseGroup> reverse_groups;
    std::map<std::pair<i64, i64>, std::size_t> group_index;
    auto canonical_ids = [&](const std::vector<i64>& ids) {
        std::set<i64> rows;
        for (auto j : ids)
            rows.insert(canonical_by_source[j].begin(), canonical_by_source[j].end());
        return values(rows);
    };
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        auto& n = nodes[i];
        auto [li, ri, compatible] = brackets(n.geometry);
        n.positive = std::any_of(n.sources.begin(), n.sources.end(), positive);
        if (compatible) {
            auto [it, fresh] = group_index.emplace(std::make_pair(li, ri), reverse_groups.size());
            if (fresh)
                reverse_groups.push_back({li, ri, {}});
            reverse_groups[it->second].nodes.push_back(i);
        } else {
            auto left = flank(li, true), right = flank(ri, false);
            Branch b;
            b.kind = "reverse_orientation_unresolved";
            if (capture_audit)
                b.audit =
                    Value::object({{"branch_type", b.kind},
                                   {"source_original_path_indices", values(n.sources)},
                                   {"support_status", "no_compatible_two_sided_macro_flanks"},
                                   {"independently_supported", false},
                                   {"geometry", geometry_value(n.geometry)},
                                   {"flanks", Value::object({{"left", std::move(left.audit)},
                                                             {"right", std::move(right.audit)}})},
                                   {"original_footprint_node_indices", Value::array({i})},
                                   {"canonical_run_indices", canonical_ids(n.sources)}});
            out.branches.push_back(std::move(b));
        }
    }
    i64 used = 0, hypothesis_steps = 0, hypothesis_count = 0;
    bool exhausted = false, hypothesis_exhausted = false;
    std::set<i64> covered_nodes;
    auto admit = [&]() {
        if (used >= 200000) {
            exhausted = true;
            return false;
        }
        ++used;
        return true;
    };
    for (auto& group : reverse_groups) {
        auto li = group.li, ri = group.ri;
        auto& indices = group.nodes;
        std::sort(indices.begin(), indices.end(), [&](auto i, auto j) {
            auto& a = nodes[i].geometry;
            auto& b = nodes[j].geometry;
            return std::tie(a.qs, a.qe, a.ts, i) < std::tie(b.qs, b.qe, b.ts, j);
        });
        std::map<i64, std::vector<i64>> predecessors, successors;
        for (std::size_t ai = 0; ai < indices.size() && !exhausted; ++ai) {
            auto a = indices[ai];
            for (std::size_t bi = ai + 1; bi < indices.size(); ++bi) {
                if (!admit())
                    break;
                auto b = indices[bi];
                auto& p = nodes[a].geometry;
                auto& r = nodes[b].geometry;
                if (p.qe <= r.qs && taxis(p).first >= taxis(r).second) {
                    predecessors[b].push_back(a);
                    successors[a].push_back(b);
                }
            }
        }
        std::vector<std::vector<i64>> hypotheses;
        std::set<std::vector<i64>> seen;
        for (bool supported_only : {false, true}) {
            std::set<i64> eligible;
            for (auto i : indices)
                if (!supported_only || nodes[i].positive)
                    eligible.insert(i);
            std::map<i64, i64> forward, previous, backward, following;
            for (auto i : indices) {
                if (!eligible.count(i))
                    continue;
                i64 pred = -1;
                for (auto j : predecessors[i])
                    if (eligible.count(j) && (pred < 0 || std::make_pair(forward[j], -j) >
                                                              std::make_pair(forward[pred], -pred)))
                        pred = j;
                forward[i] = nodes[i].paired + (pred < 0 ? 0 : forward[pred]);
                previous[i] = pred;
            }
            for (auto it = indices.rbegin(); it != indices.rend(); ++it) {
                auto i = *it;
                if (!eligible.count(i))
                    continue;
                i64 next = -1;
                for (auto j : successors[i])
                    if (eligible.count(j) &&
                        (next < 0 ||
                         std::make_pair(backward[j], -j) > std::make_pair(backward[next], -next)))
                        next = j;
                backward[i] = nodes[i].paired + (next < 0 ? 0 : backward[next]);
                following[i] = next;
            }
            for (auto i : indices) {
                if (!eligible.count(i))
                    continue;
                std::vector<i64> chain;
                i64 cursor = i;
                while (cursor >= 0) {
                    if (hypothesis_steps >= 200000) {
                        hypothesis_exhausted = true;
                        break;
                    }
                    ++hypothesis_steps;
                    chain.push_back(cursor);
                    cursor = previous[cursor];
                }
                if (hypothesis_exhausted)
                    break;
                std::reverse(chain.begin(), chain.end());
                cursor = following[i];
                while (cursor >= 0) {
                    if (hypothesis_steps >= 200000) {
                        hypothesis_exhausted = true;
                        break;
                    }
                    ++hypothesis_steps;
                    chain.push_back(cursor);
                    cursor = following[cursor];
                }
                if (hypothesis_exhausted)
                    break;
                if (seen.count(chain))
                    continue;
                if (hypothesis_count >= 256) {
                    hypothesis_exhausted = true;
                    break;
                }
                seen.insert(chain);
                hypotheses.push_back(chain);
                ++hypothesis_count;
                covered_nodes.insert(chain.begin(), chain.end());
            }
            if (hypothesis_exhausted)
                break;
        }
        std::set<i64> nested;
        for (i64 i = li + 1; i < ri; ++i)
            nested.insert(raw_indices[i]);
        for (auto& chain : hypotheses) {
            std::set<i64> root_set;
            for (auto i : chain)
                root_set.insert(nodes[i].sources.begin(), nodes[i].sources.end());
            std::vector<i64> roots(root_set.begin(), root_set.end());
            RelationPaths originals;
            for (auto j : roots)
                originals.push_back(paths[j]);
            auto members = relation_runs(originals).paths;
            std::set<i64> original_set;
            for (auto& p : members) {
                auto ids = sources(p, p.qs, p.qe);
                original_set.insert(ids.begin(), ids.end());
            }
            std::vector<i64> original(original_set.begin(), original_set.end());
            std::map<Line, dna::Spans> coverage;
            for (auto& p : members)
                coverage[{p.reverse, diagonal(p)}].push_back({p.qs, p.qe});
            for (auto& [line, spans] : coverage)
                spans = dna::coalesce(std::move(spans));
            std::vector<i64> qualified;
            for (auto j : original) {
                if (!positive(j))
                    continue;
                bool fully = true;
                for (auto& p : source_runs[j]) {
                    auto it = coverage.find({p.reverse, diagonal(p)});
                    bool found = false;
                    if (it != coverage.end())
                        for (auto span : it->second)
                            if (span.start <= p.qs && p.qe <= span.end) {
                                found = true;
                                break;
                            }
                    if (!found) {
                        fully = false;
                        break;
                    }
                }
                if (fully)
                    qualified.push_back(j);
            }
            std::set<i64> qualified_set(qualified.begin(), qualified.end());
            i64 qualified_coverage = 0, branch_pairs = 0;
            dna::Spans paired_spans;
            for (auto& p : members) {
                dna::Spans spans;
                for (auto [start, end, j] : hits(p, p.qs, p.qe))
                    if (qualified_set.count(j))
                        spans.push_back({std::max(p.qs, start), std::min(p.qe, end)});
                qualified_coverage += dna::coverage(std::move(spans));
                branch_pairs += p.qe - p.qs;
                paired_spans.push_back({p.qs, p.qe});
            }
            i64 paired = dna::coverage(std::move(paired_spans));
            bool local_sequence = qualified_coverage == branch_pairs;
            auto left = flank(li, true), right = flank(ri, false);
            bool flank_sequence = left.supported && right.supported;
            bool supported = paired >= 2 && local_sequence && flank_sequence;
            std::string status = supported ? "supported_original_path_evidence_and_flank_geometry"
                                 : paired < 2 ? "single_reverse_pair_insufficient"
                                 : !local_sequence
                                     ? "qualified_original_paths_do_not_cover_branch_pairs"
                                     : "flank_boundary_evidence_below_fixed_log100";
            auto outside = Value::array();
            if (capture_audit)
                for (auto j : original)
                    if (!qualified_set.count(j))
                        outside.push(j);
            auto paired_geometry = Value::array();
            if (capture_audit)
                for (auto& p : members) {
                    auto value = geometry_value(p);
                    value["strand"] = p.reverse ? "-" : "+";
                    paired_geometry.push(std::move(value));
                }
            auto edges = Value::array();
            if (capture_audit)
                for (std::size_t i = 1; i < chain.size(); ++i)
                    edges.push(Value::array({chain[i - 1], chain[i]}));
            Branch b;
            b.kind = paired >= 2 ? "inversion_branch_candidate" : "reverse_orientation_unresolved";
            b.supported = supported;
            b.qualified = qualified;
            if (capture_audit) {
                b.audit = Value::object(
                    {{"branch_type", b.kind},
                     {"source_original_path_indices", values(original)},
                     {"supported_source_original_path_indices", values(qualified)},
                     {"unsupported_or_outside_source_original_path_indices", std::move(outside)},
                     {"qualified_original_path_paired_coverage", qualified_coverage},
                     {"branch_distinct_pair_count", branch_pairs},
                     {"support_status", status},
                     {"independently_supported", supported},
                     {"geometry", geometry_value(span(members))},
                     {"flanks", Value::object({{"left", std::move(left.audit)},
                                               {"right", std::move(right.audit)}})},
                     {"original_footprint_node_indices", values(chain)},
                     {"canonical_run_indices", canonical_ids(roots)},
                     {"canonical_run_indices_are_overlap_references_only", true},
                     {"paired_geometry", std::move(paired_geometry)},
                     {"reverse_order_edges", std::move(edges)},
                     {"distinct_paired_query_bases", paired},
                     {"nested_macro_consistent_fragment_indices", values(nested)},
                     {"event_history", nested.empty()
                                           ? "orientation_branch_not_unique_inversion_history"
                                           : "compound_or_nested_rearrangement_history_unresolved"},
                     {"placement_uniqueness", hypotheses.size() > 1
                                                  ? "not_established_multiple_hypotheses"
                                                  : "not_certified_unique"},
                     {"original_path_sequence_supported", local_sequence},
                     {"flank_path_sequence_supported", flank_sequence},
                     {"evidence_aggregation",
                      "individual_original_path_scores_not_summed_or_probability"}});
            }
            out.branches.push_back(std::move(b));
        }
    }
    struct Motif {
        std::pair<i64, i64> q, t;
        std::vector<i64> original;
    };
    std::vector<Motif> motifs;
    std::set<i64> copy_runs;
    for (std::size_t i = 0; i < runs.size() && !exhausted; ++i) {
        auto& a = runs[i];
        for (auto j = i + 1; j < runs.size(); ++j) {
            if (!admit())
                break;
            auto& b = runs[j];
            i64 qs = std::max(a.qs, b.qs), qe = std::min(a.qe, b.qe);
            if (qe - qs >= 2) {
                auto ta = target_at(a, qs, qe), tb = target_at(b, qs, qe);
                if (ta.second <= tb.first || tb.second <= ta.first) {
                    motifs.push_back({{qs, qe}, ta, sources(a, qs, qe)});
                    motifs.push_back({{qs, qe}, tb, sources(b, qs, qe)});
                    copy_runs.insert(i);
                    copy_runs.insert(j);
                }
            }
            i64 ts = std::max(a.ts, b.ts), te = std::min(a.te, b.te);
            if (te - ts >= 2) {
                auto qa = query_at(a, ts, te), qb = query_at(b, ts, te);
                if (qa.second <= qb.first || qb.second <= qa.first) {
                    motifs.push_back({qa, {ts, te}, sources(a, qa.first, qa.second)});
                    motifs.push_back({qb, {ts, te}, sources(b, qb.first, qb.second)});
                    copy_runs.insert(i);
                    copy_runs.insert(j);
                }
            }
        }
    }
    struct Placement {
        int axis;
        i64 start, end;
    };
    std::vector<Placement> placement;
    std::map<std::tuple<int, i64, i64>, i64> interval_to_node;
    for (int axis : {0, 1}) {
        std::set<std::pair<i64, i64>> spans;
        for (auto& m : motifs)
            spans.insert(axis ? m.t : m.q);
        i64 end = -1, node = -1;
        for (auto [start, stop] : spans) {
            if (end < 0 || start >= end) {
                node = placement.size();
                placement.push_back({axis, start, stop});
                end = stop;
            } else {
                end = std::max(end, stop);
                placement[node].end = end;
            }
            interval_to_node[{axis, start, stop}] = node;
        }
    }
    std::vector<i64> parent(placement.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](i64 i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    struct Link {
        i64 a, b;
        std::vector<i64> sources;
    };
    std::vector<Link> links;
    for (auto& m : motifs) {
        i64 a = interval_to_node.at({0, m.q.first, m.q.second}),
            b = interval_to_node.at({1, m.t.first, m.t.second});
        parent[find(a)] = find(b);
        links.push_back({a, b, m.original});
    }
    std::vector<std::vector<i64>> components;
    std::map<i64, std::size_t> component_index;
    for (std::size_t i = 0; i < placement.size(); ++i) {
        auto [it, fresh] = component_index.emplace(find(i), components.size());
        if (fresh)
            components.emplace_back();
        components[it->second].push_back(i);
    }
    auto copies = Value::array();
    for (auto& members : components) {
        std::set<i64> subset(members.begin(), members.end()), original;
        auto placements = Value::array();
        i64 nq = 0, nt = 0;
        for (auto i : members) {
            auto p = placement[i];
            nq += p.axis == 0;
            nt += p.axis == 1;
            if (capture_audit)
                placements.push(Value::object(
                    {{"axis", p.axis ? "target" : "query"}, {"start", p.start}, {"end", p.end}}));
        }
        for (auto& link : links)
            if (subset.count(link.a) && subset.count(link.b))
                original.insert(link.sources.begin(), link.sources.end());
        bool differential = nq != nt,
             supported =
                 !original.empty() && std::all_of(original.begin(), original.end(), positive);
        if (capture_audit) {
            std::ostringstream id;
            id << "copy-placement-" << std::setfill('0') << std::setw(5)
               << std::get<Value::Array>(copies.data).size();
            copies.push(Value::object(
                {{"branch_id", id.str()},
                 {"branch_type",
                  differential ? "relative_copy_placement_candidate" : "copy_placement_ambiguous"},
                 {"source_original_path_indices", values(original)},
                 {"independently_supported", false},
                 {"support_status", "two_axis_mapping_multiplicity_not_copy_history"},
                 {"observed_query_placements", nq},
                 {"observed_target_placements", nt},
                 {"placements", std::move(placements)},
                 {"event_polarity", differential
                                        ? "unresolved_gain_vs_loss_vs_missing_candidate"
                                        : "both_axes_multiple_placements_no_copy_change_claim"},
                 {"limitations",
                  Value::array({"placement_footprints_not_verified_whole_gene_copy_counts",
                                "fragmentation_and_missing_candidates_can_change_multiplicity"})},
                 {"original_path_sequence_supported", supported}}));
        }
    }
    for (std::size_t i = 0; i < runs.size(); ++i) {
        auto& p = runs[i];
        if (p.reverse != macro)
            continue;
        i64 selected = representative_count(p);
        if (selected == p.qe - p.qs)
            continue;
        auto [li, ri, compatible] = brackets(p);
        auto original = sources(p, p.qs, p.qe);
        auto left = flank(li, true), right = flank(ri, false);
        Branch b;
        b.kind = copy_runs.count(i) ? "copy_placement_ambiguous"
                 : compatible       ? "within_corridor_alternative_unresolved"
                                    : "relocation_or_paralog_unresolved";
        if (capture_audit)
            b.audit = Value::object(
                {{"branch_type", b.kind},
                 {"source_original_path_indices", values(original)},
                 {"support_status", "secondary_is_not_an_SV_call"},
                 {"independently_supported", false},
                 {"geometry", geometry_value(p)},
                 {"flanks", Value::object({{"left", std::move(left.audit)},
                                           {"right", std::move(right.audit)}})},
                 {"canonical_run_indices", Value::array({i})},
                 {"representative_paired_bases", selected},
                 {"unresolved_explanations",
                  b.kind == "relocation_or_paralog_unresolved"
                      ? Value::array({"relocation", "in_place_loss_plus_ectopic_paralog",
                                      "missing_candidate"})
                      : Value::array()}});
        out.branches.push_back(std::move(b));
    }
    auto branch_values = Value::array();
    i64 supported_count = 0;
    for (std::size_t i = 0; i < out.branches.size(); ++i) {
        auto& b = out.branches[i];
        supported_count += b.kind == "inversion_branch_candidate" && b.supported;
        if (capture_audit) {
            std::ostringstream id;
            id << "structural-branch-" << std::setfill('0') << std::setw(5) << i;
            b.audit["branch_id"] = id.str();
            branch_values.push(b.audit);
        }
    }
    auto node_values = Value::array();
    if (capture_audit)
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            auto& n = nodes[i];
            auto geometry = geometry_value(n.geometry);
            geometry["strand"] = n.geometry.reverse ? "-" : "+";
            node_values.push(
                Value::object({{"node_index", i},
                               {"source_original_path_indices", values(n.sources)},
                               {"geometry", std::move(geometry)},
                               {"whole_original_evidence_supported", n.positive},
                               {"in_materialized_hypothesis", bool(covered_nodes.count(i))}}));
        }
    out.status = exhausted              ? "partial_topology_budget_exhausted"
                 : hypothesis_exhausted ? "partial_hypothesis_budget_exhausted"
                                        : "completed";
    auto& a = out.audit;
    a["status"] = out.status;
    a["representative_direction"] = macro ? "-" : "+";
    a["branches"] = std::move(branch_values);
    a["copy_relations"] = std::move(copies);
    a["sequence_support_log_threshold"] = std::log(100.);
    a["conditional_null_alpha"] = .01;
    a["global_orientation_relation"] =
        macro ? "global_reverse_relationship_candidate" : "forward_backbone_relationship_candidate";
    a["macro_consistent_backbone_fragments"] = raw.size();
    a["supported_macro_footprint_pieces"] = scaffold.size();
    a["opposite_orientation_backbone_fragments_ignored"] = order.paths.size() - raw.size();
    a["topology_pair_checks"] = used;
    a["topology_pair_budget"] = 200000;
    a["reverse_hypothesis_count"] = hypothesis_count;
    a["reverse_hypothesis_budget"] = 256;
    a["hypothesis_traceback_steps"] = hypothesis_steps;
    a["hypothesis_traceback_budget"] = 200000;
    a["hypothesis_enumeration_exhausted"] = hypothesis_exhausted;
    a["reverse_original_footprint_nodes"] = std::move(node_values);
    a["unmaterialized_reverse_footprint_nodes"] = nodes.size() - covered_nodes.size();
    a["hypothesis_policy"] =
        "node_covering_best_through_paths_all_and_supported_subgraphs_not_all_paths";
    a["source_index_counts"] = Value::object({{"source_lookup_calls", source_counts.calls},
                                              {"source_tree_nodes_visited", source_counts.nodes},
                                              {"source_run_hits_enumerated", source_counts.hits}});
    a["supported_inversion_branch_count"] = supported_count;
    a["limitations"] = Value::array(
        {"supported_branch_is_not_an_SV_posterior", "relocation_vs_paralogy_can_be_nonidentifiable",
         "copy_gain_vs_loss_needs_additional_evidence",
         "all_original_CIGARs_retained_without_stitching",
         "atomic_original_footprint_overlap_can_miss_partial_path_switches",
         "competing_supported_hypotheses_are_not_unique_SV_calls",
         "nested_topology_does_not_identify_rearrangement_event_history"});
    return out;
}
struct Representative {
    RelationPaths paths;
    Value audit;
};
inline Representative select_representative(const RelationPaths& paths, const Order& order,
                                            const Graph& graph, bool capture_audit = true) {
    Representative out;
    std::vector<RankRun> runs;
    std::vector<i64> offsets{0}, branches;
    auto append = [&](const RelationPaths& ps) {
        for (auto& p : ps)
            for (auto& r : dna::paired_segments(p))
                runs.push_back({r.qs, r.qe, r.ts, r.te, r.reverse ? -1 : 1});
        offsets.push_back(runs.size());
    };
    append(order.paths);
    for (std::size_t i = 0; i < graph.branches.size(); ++i) {
        auto& b = graph.branches[i];
        if (b.kind != "inversion_branch_candidate" || !b.supported)
            continue;
        branches.push_back(i);
        RelationPaths ps;
        for (auto j : b.qualified)
            ps.push_back(paths[j]);
        append(ps);
    }
    std::unique_ptr<RepResult> result(static_cast<RepResult*>(
        lia_representative(runs.data(), offsets.data(), offsets.size() - 1, 2000000, 20000000)));
    if (!result)
        throw std::runtime_error(lia_error());
    auto& r = *result;
    if (r.status == 2) {
        out.paths = order.paths;
        out.audit = Value::object(
            {{"status", "not_ranked_non_bijective_backbone"},
             {"base_alignments", capture_audit ? paths_value(out.paths) : Value::array()},
             {"original_graph_unchanged", true},
             {"sv_calls", Value::array()},
             {"work_used", r.used}});
        return out;
    }
    if (r.current) {
        for (auto p : r.paths)
            out.paths.push_back({p.qs, p.qe, p.ts, p.te, p.strand != 1,
                                 std::to_string(p.qe - p.qs) + "M",
                                 "structural-representative-" + std::to_string(out.paths.size())});
    } else
        out.paths = order.paths;
    auto branch_id = [&](i64 group) {
        std::ostringstream id;
        id << "structural-branch-" << std::setfill('0') << std::setw(5) << branches.at(group - 1);
        return id.str();
    };
    auto exchanges = Value::array();
    if (capture_audit)
        for (auto e : r.exchanges)
            exchanges.push(Value::object({{"branch_id", branch_id(e.branch)},
                                          {"net_gain", e.gain},
                                          {"pairs_before", e.before},
                                          {"pairs_after", e.after},
                                          {"tied_max_gain_hypotheses", e.tied}}));
    auto history = Value::array();
    i64 start = 0;
    if (capture_audit)
        for (auto end : r.history) {
            auto audits = Value::array();
            for (i64 i = start; i < end; ++i) {
                auto a = r.audits[i];
                const char* status = a.status == 0   ? "non_bijective_hypothesis_unresolved"
                                     : a.status == 1 ? "already_represented"
                                     : a.status == 2 ? "positive_exchange_candidate"
                                                     : "competing_placement_unresolved";
                auto row = Value::object({{"branch_id", branch_id(a.branch)}, {"status", status}});
                if (a.status) {
                    row["new_pairs"] = a.fresh;
                    row["displaced_pairs"] = a.displaced;
                    row["net_gain"] = a.gain;
                }
                audits.push(std::move(row));
            }
            history.push(std::move(audits));
            start = end;
        }
    out.audit = Value::object(
        {{"schema_version", "structural-capacity-one-greedy-prototype-1"},
         {"status", r.status == 1 ? "partial_representative_budget_exhausted" : "completed"},
         {"base_alignments", capture_audit ? paths_value(out.paths) : Value::array()},
         {"original_graph_unchanged", true},
         {"sv_calls", Value::array()},
         {"exchanges", std::move(exchanges)},
         {"competition_history", std::move(history)},
         {"work_used", r.used},
         {"work_limit", 20000000},
         {"stored_pair_records", r.stored},
         {"pair_limit", 2000000},
         {"upstream_graph_status", graph.status},
         {"interpretation",
          "Capacity-one representative only; all original graph alternatives remain available."},
         {"limitations",
          Value::array({"greedy_not_global_optimum", "ties_not_unique_orthology",
                        "copies_not_fully_represented",
                        "unsupported_or_unenumerated_branches_not_recovered",
                        "net_pair_gain_not_statistical_evidence",
                        "query_first_ties_can_change_representative_after_axis_swap",
                        "CIGAR_parsing_and_output_compression_outside_visit_budget"})}});
    return out;
}
}  // namespace standalone
