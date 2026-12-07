#pragma once
#include <engine/regional.hpp>
#include <limits>

namespace standalone::component {

using Wide = __int128_t;
using Pairs = std::set<Pair>;

inline i64 narrow(Wide n) {
    if (n < std::numeric_limits<i64>::min() || n > std::numeric_limits<i64>::max())
        throw std::overflow_error("Component score exceeds JSON integer range");
    return static_cast<i64>(n);
}
inline Value pair_value(const Pair& p) {
    return Value::array({p.q, p.t, p.strand ? "-" : "+"});
}
template <class Range> inline Value pair_values(const Range& ps) {
    auto out = Value::array();
    for (const auto& p : ps)
        out.push(pair_value(p));
    return out;
}
inline char complement_base(char c) {
    switch (c) {
    case 'A':
        return 'T';
    case 'C':
        return 'G';
    case 'G':
        return 'C';
    case 'T':
        return 'A';
    case 'R':
        return 'Y';
    case 'Y':
        return 'R';
    case 'S':
        return 'S';
    case 'W':
        return 'W';
    case 'K':
        return 'M';
    case 'M':
        return 'K';
    case 'B':
        return 'V';
    case 'D':
        return 'H';
    case 'H':
        return 'D';
    case 'V':
        return 'B';
    default:
        return c;
    }
}
inline i64 substitution(char a, char b) {
    if (base(a) < 0 || base(b) < 0)
        return -1000000;
    if (a == b)
        return 2;
    return ((a == 'A' && b == 'G') || (a == 'G' && b == 'A') || (a == 'C' && b == 'T') ||
            (a == 'T' && b == 'C'))
               ? -1
               : -2;
}
inline Wide node_score(const std::string& q, const std::string& t, const Pair& p) {
    return substitution(q.at(p.q), p.strand ? complement_base(t.at(p.t)) : t.at(p.t));
}
inline Wide gap_cost(Wide n) {
    return n ? n + 3 : 0;
}

struct Edge {
    Wide score = 0, query_gap = 0, target_gap = 0;
    const char* split_reason = nullptr;
    bool has_gaps = false;
};
inline Edge edge(const Pair& a, const Pair& b, i64 nt, i64 max_gap) {
    Edge out;
    if (a.strand != b.strand) {
        out.split_reason = "strand_change";
        return out;
    }
    Wide oa = a.strand ? Wide(nt) - 1 - a.t : Wide(a.t);
    Wide ob = b.strand ? Wide(nt) - 1 - b.t : Wide(b.t);
    if (ob <= oa) {
        out.split_reason = "target_non_increasing";
        return out;
    }
    out.has_gaps = true;
    out.query_gap = Wide(b.q) - a.q - 1;
    out.target_gap = ob - oa - 1;
    Wide mx = std::max(out.query_gap, out.target_gap);
    Wide mn = std::min(out.query_gap, out.target_gap);
    if (mx > max_gap)
        out.split_reason = "gap_over_max_gap";
    else if (mx > Wide(8) * std::max(Wide(32), mn))
        out.split_reason = "strong_imbalance";
    else
        out.score = -gap_cost(out.query_gap) - gap_cost(out.target_gap);
    return out;
}
struct Summary {
    Wide score = 0;
    i64 pairs = 0, walk_count = 0;
    Value value() const {
        return Value::object(
            {{"score", narrow(score)}, {"pairs", pairs}, {"walk_count", walk_count}});
    }
};
struct Transaction {
    std::string status = "candidate";
    Pairs old_query, external_removed, protected_removed, removed, added;
    std::vector<Pair> boundary_pairs;
    Summary before, after;
    bool scored = false, committed = false;
};

// Each transaction modifies only its exact query interval and external target
// conflicts, using 128-bit score arithmetic with rollback on rejection.
class State {
  public:
    const std::string& query;
    const std::string& target;
    i64 max_gap;
    Pairs ordered, protected_pairs;
    std::unordered_map<i64, Pair> by_query, by_target;
    Wide nodes = 0, edges = 0;
    i64 splits = 0;

    State(const std::string& q, const std::string& t, const Pairs& selected,
          const Pairs& protected_input, i64 gap)
        : query(q), target(t), max_gap(gap), protected_pairs(protected_input) {
        if (gap < 0)
            throw std::invalid_argument("Negative component max_gap");
        by_query.reserve(selected.size());
        by_target.reserve(selected.size());
        for (const auto& p : selected) {
            validate(p);
            if (by_query.count(p.q) || by_target.count(p.t))
                throw std::invalid_argument("Baseline is not capacity one");
            insert(p);
        }
        for (const auto& p : protected_pairs)
            validate(p);
    }
    void validate(const Pair& p) const {
        if (p.q < 0 || p.t < 0 || p.q >= i64(query.size()) || p.t >= i64(target.size()) ||
            p.strand < 0 || p.strand > 1)
            throw std::invalid_argument("Component pair bounds");
    }
    Summary summary() const {
        return {nodes + edges, i64(ordered.size()), ordered.empty() ? 0 : splits + 1};
    }
    void edge_add(const Pair& a, const Pair& b, i64 sign) {
        auto e = edge(a, b, target.size(), max_gap);
        edges += Wide(sign) * e.score;
        if (e.split_reason)
            splits += sign;
    }
    bool insert(const Pair& p) {
        auto [it, fresh] = ordered.insert(p);
        if (!fresh)
            return false;
        auto next = std::next(it);
        bool has_prev = it != ordered.begin(), has_next = next != ordered.end();
        if (has_prev && has_next)
            edge_add(*std::prev(it), *next, -1);
        if (has_prev)
            edge_add(*std::prev(it), p, 1);
        if (has_next)
            edge_add(p, *next, 1);
        nodes += node_score(query, target, p);
        by_query[p.q] = p;
        by_target[p.t] = p;
        return true;
    }
    bool remove(const Pair& p) {
        auto it = ordered.find(p);
        if (it == ordered.end())
            return false;
        auto next = std::next(it);
        bool has_prev = it != ordered.begin(), has_next = next != ordered.end();
        if (has_prev)
            edge_add(*std::prev(it), p, -1);
        if (has_next)
            edge_add(p, *next, -1);
        if (has_prev && has_next)
            edge_add(*std::prev(it), *next, 1);
        nodes -= node_score(query, target, p);
        by_query.erase(p.q);
        by_target.erase(p.t);
        ordered.erase(it);
        return true;
    }
    Transaction evaluate(i64 qs, i64 qe, const Pairs& candidate, const Pairs& required,
                         i64 minimum_gain) {
        if (qs < 0 || qs > qe || qe > i64(query.size()))
            throw std::invalid_argument("Component transaction interval");
        for (const auto& p : candidate)
            validate(p);
        Transaction out;
        auto first = ordered.lower_bound(Pair{qs, std::numeric_limits<i64>::min(), 0});
        for (auto it = first; it != ordered.end() && it->q < qe; ++it)
            out.old_query.insert(*it);
        for (const auto& p : candidate) {
            auto found = by_target.find(p.t);
            if (found != by_target.end() && !out.old_query.count(found->second) &&
                !candidate.count(found->second))
                out.external_removed.insert(found->second);
            if (!out.old_query.count(p))
                out.added.insert(p);
        }
        for (const auto& p : out.old_query)
            if (!candidate.count(p))
                out.removed.insert(p);
        out.removed.insert(out.external_removed.begin(), out.external_removed.end());
        for (const auto& p : out.removed)
            if (protected_pairs.count(p))
                out.protected_removed.insert(p);
        for (i64 q : {qs - 1, qs, qe - 1, qe}) {
            auto it = by_query.find(q);
            if (it != by_query.end())
                out.boundary_pairs.push_back(it->second);
        }
        out.before = out.after = summary();
        for (const auto& p : required)
            if (!ordered.count(p)) {
                out.status = "stale_fixed_boundary";
                return out;
            }
        for (const auto& p : required)
            if (!candidate.count(p)) {
                out.status = "candidate_lost_fixed_boundary";
                return out;
            }
        if (candidate.empty()) {
            out.status = "empty_candidate";
            return out;
        }
        for (const auto& p : candidate)
            if (p.q < qs || p.q >= qe) {
                out.status = "candidate_query_outside_path";
                return out;
            }
        if (!out.protected_removed.empty()) {
            out.status = "protected_anchor_removal";
            return out;
        }
        if (candidate.size() < out.old_query.size()) {
            out.status = "query_interval_paired_bases_decreased";
            return out;
        }
        std::unordered_set<i64> qs_seen, ts_seen;
        bool bad_query = false, bad_target = false;
        for (const auto& p : candidate) {
            bad_query |= !qs_seen.insert(p.q).second;
            bad_target |= !ts_seen.insert(p.t).second;
        }
        if (bad_query) {
            out.status = "query_capacity_violation";
            return out;
        }
        if (bad_target) {
            out.status = "target_capacity_violation";
            return out;
        }
        for (const auto& p : out.removed)
            remove(p);
        for (const auto& p : out.added)
            insert(p);
        out.after = summary();
        out.scored = true;
        if (out.after.score - out.before.score < Wide(minimum_gain)) {
            out.status = "context_score_gain_below_minimum";
            for (const auto& p : out.added)
                remove(p);
            for (const auto& p : out.removed)
                insert(p);
        } else {
            out.status = "accepted";
            out.committed = true;
        }
        return out;
    }
};

struct WalkScore {
    Wide score = 0;
    Value audit;
};
inline WalkScore multiwalk_score(const std::string& q, const std::string& t, const Pairs& ps,
                                 i64 max_gap) {
    std::vector<std::vector<Pair>> walks;
    auto split_audit = Value::array();
    for (const auto& p : ps) {
        if (walks.empty()) {
            walks.push_back({p});
            continue;
        }
        auto left = walks.back().back();
        auto e = edge(left, p, t.size(), max_gap);
        if (e.split_reason) {
            auto split = Value::object(
                {{"reason", e.split_reason}, {"left", pair_value(left)}, {"right", pair_value(p)}});
            if (e.has_gaps) {
                split["query_gap"] = narrow(e.query_gap);
                split["target_gap"] = narrow(e.target_gap);
            }
            split_audit.push(std::move(split));
            walks.push_back({p});
        } else
            walks.back().push_back(p);
    }
    auto walk_audit = Value::array();
    Wide total = 0;
    for (const auto& walk : walks) {
        Wide score = 0, query_gap_bases = 0, target_gap_bases = 0;
        i64 gap_runs = 0;
        for (std::size_t i = 0; i < walk.size(); ++i) {
            score += node_score(q, t, walk[i]);
            if (!i)
                continue;
            auto e = edge(walk[i - 1], walk[i], t.size(), max_gap);
            if (e.query_gap) {
                query_gap_bases += e.query_gap;
                ++gap_runs;
            }
            if (e.target_gap) {
                target_gap_bases += e.target_gap;
                ++gap_runs;
            }
            score += e.score;
        }
        const auto& first = walk.front();
        const auto& last = walk.back();
        i64 start = first.strand ? i64(t.size()) - 1 - first.t : first.t;
        i64 end = last.strand ? i64(t.size()) - 1 - last.t : last.t;
        walk_audit.push(Value::object({{"query_interval", Value::array({first.q, last.q + 1})},
                                       {"target_oriented_interval", Value::array({start, end + 1})},
                                       {"strand", first.strand ? "-" : "+"},
                                       {"pairs", walk.size()},
                                       {"score", narrow(score)},
                                       {"query_gap_bases", narrow(query_gap_bases)},
                                       {"target_gap_bases", narrow(target_gap_bases)},
                                       {"gap_runs", gap_runs}}));
        total += score;
    }
    return {total, Value::object({{"pairs", ps.size()},
                                  {"walk_count", walks.size()},
                                  {"score", narrow(total)},
                                  {"walks", std::move(walk_audit)},
                                  {"splits", std::move(split_audit)}})};
}
inline Value boundary_connections(const Transaction& tr, i64 qs, i64 qe) {
    std::map<i64, Pair> by_query;
    for (const auto& p : tr.boundary_pairs)
        by_query[p.q] = p;
    auto out = Value::array();
    for (int side = 0; side < 2; ++side) {
        auto in = by_query.find(side ? qe - 1 : qs), ex = by_query.find(side ? qe : qs - 1);
        if (in == by_query.end() || ex == by_query.end() || !tr.old_query.count(in->second))
            continue;
        const auto& inside = in->second;
        const auto& outside = ex->second;
        bool same = inside.strand == outside.strand;
        i64 step = inside.strand ? -1 : 1, expected = inside.t + (side ? step : -step);
        out.push(Value::object({{"side", side ? "right" : "left"},
                                {"inside_pair", pair_value(inside)},
                                {"outside_pair", pair_value(outside)},
                                {"same_strand", same},
                                {"contiguous", same && outside.t == expected}}));
    }
    return out;
}
inline Value transaction_record(const std::string& q, const std::string& t, const Transaction& tr,
                                const Pairs& candidate, const Pairs& required, const Value& window,
                                const RelationPath& path, i64 max_gap) {
    auto old_walk = multiwalk_score(q, t, tr.old_query, max_gap);
    auto new_walk = multiwalk_score(q, t, candidate, max_gap);
    Wide added_score = 0, removed_score = 0, external_score = 0;
    for (const auto& p : tr.added)
        added_score += node_score(q, t, p);
    for (const auto& p : tr.removed)
        removed_score += node_score(q, t, p);
    for (const auto& p : tr.external_removed)
        external_score += node_score(q, t, p);
    i64 common = i64(candidate.size()) - i64(tr.added.size());
    i64 removed_in_query = i64(tr.old_query.size()) - common;
    auto out = Value::object(
        {{"active_rule", "remove_complete_query_interval_plus_exact_external_target_conflicts"},
         {"path", path_value(path)},
         {"window", window},
         {"query_interval", Value::array({path.qs, path.qe})},
         {"fixed_boundary_pairs", pair_values(required)},
         {"fixed_boundary_pair_count", required.size()},
         {"old_walk", std::move(old_walk.audit)},
         {"new_walk", std::move(new_walk.audit)},
         {"score_gain", narrow(new_walk.score - old_walk.score)},
         {"old_pairs", tr.old_query.size()},
         {"new_pairs", candidate.size()},
         {"common_pairs", common},
         {"removed_pairs", tr.removed.size()},
         {"removed_in_query_pairs", removed_in_query},
         {"added_pairs", tr.added.size()},
         {"external_removed_pairs", pair_values(tr.external_removed)},
         {"external_removed_pair_count", tr.external_removed.size()},
         {"protected_removed", pair_values(tr.protected_removed)},
         {"protected_removed_count", tr.protected_removed.size()},
         {"boundary_connections", boundary_connections(tr, path.qs, path.qe)},
         {"new_walk_nonpositive", new_walk.score <= 0},
         {"global_pairs_before", tr.before.pairs},
         {"global_pairs_after", tr.before.pairs - i64(tr.removed.size()) + i64(tr.added.size())},
         {"global_pair_delta", i64(tr.added.size()) - i64(tr.removed.size())},
         {"status", tr.status},
         {"added_substitution_score", narrow(added_score)},
         {"removed_substitution_score", narrow(removed_score)},
         {"external_removed_substitution_score", narrow(external_score)},
         {"added_substitution_nonpositive", !tr.added.empty() && added_score <= 0}});
    if (tr.scored) {
        out["old_global_state"] = tr.before.value();
        out["new_global_state"] = tr.after.value();
        out["context_score_gain"] = narrow(tr.after.score - tr.before.score);
    }
    return out;
}

}  // namespace standalone::component
