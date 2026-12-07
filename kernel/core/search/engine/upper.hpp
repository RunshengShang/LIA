#pragma once
#include <engine/relation_graph.hpp>
extern "C" int lia_affine_tail(const char*, int, const char*, int, int, std::int64_t, std::int64_t,
                               char*, int, std::int64_t*);

namespace standalone {
struct UpperExtension {
    std::string operations;
    i64 score = 0, cells = 0;
};
inline UpperExtension linear_upper(std::string_view q, std::string_view t, i64 limit) {
    UpperExtension out;
    const i64 m = q.size(), n = t.size(), band = 16, xdrop = 30, floor = -1000000000;
    if (!m || !n || limit < 1)
        return out;
    struct Trace {
        i64 lo = 0;
        std::string ops;
    };
    std::vector<i64> previous(n + 1, floor), current(n + 1, floor);
    std::vector<Trace> trace;
    i64 used = 1, best = 0, bi = 0, bj = 0, plo = 0, phi = 0;
    previous[0] = 0;
    Trace first;
    first.ops.push_back(0);
    for (i64 j = 1; j <= std::min({n, band, xdrop / 4}); ++j) {
        if (used >= limit)
            break;
        ++used;
        previous[j] = -4 * j;
        first.ops.push_back('D');
        phi = j;
    }
    trace.push_back(std::move(first));
    bool done = false;
    for (i64 i = 1; i <= m; ++i) {
        i64 lo = std::max<i64>(0, i - band), hi = std::min(n, i + band);
        bool any = false;
        if (lo > hi)
            break;
        Trace row;
        row.lo = lo;
        row.ops.resize(hi - lo + 1);
        std::fill(current.begin() + lo, current.begin() + hi + 1, floor);
        for (i64 j = lo; j <= hi; ++j) {
            if (used >= limit) {
                done = true;
                break;
            }
            ++used;
            auto prev = [&](i64 c) { return c >= plo && c <= phi ? previous[c] : floor; };
            i64 score = prev(j) - 4;
            char op = 'I';
            if (j) {
                i64 deletion = (j > lo ? current[j - 1] : floor) - 4;
                if (deletion >= score) {
                    score = deletion;
                    op = 'D';
                }
                bool equal = q[i - 1] == t[j - 1];
                i64 diagonal = prev(j - 1) + (equal ? 2 : -3);
                if (diagonal >= score) {
                    score = diagonal;
                    op = equal ? '=' : 'X';
                }
            }
            if (score < best - xdrop)
                continue;
            current[j] = score;
            row.ops[j - lo] = op;
            any = true;
            if (score > best) {
                best = score;
                bi = i;
                bj = j;
            }
        }
        trace.push_back(std::move(row));
        if (done || !any)
            break;
        previous.swap(current);
        plo = lo;
        phi = hi;
    }
    while (bi || bj) {
        auto& row = trace.at(bi);
        char op = row.ops.at(bj - row.lo);
        if (!op)
            throw std::logic_error("Missing upper traceback");
        out.operations += op;
        bi -= op != 'D';
        bj -= op != 'I';
    }
    std::reverse(out.operations.begin(), out.operations.end());
    out.score = best;
    out.cells = used;
    return out;
}
inline UpperExtension affine_upper(std::string_view q, std::string_view t, i64 limit) {
    UpperExtension out;
    out.operations.resize(q.size() + t.size() + 1);
    std::int64_t stats[2];
    auto n = lia_affine_tail(q.data(), q.size(), t.data(), t.size(), 16, 30, limit,
                             out.operations.data(), out.operations.size(), stats);
    if (n < 0)
        throw std::runtime_error("Affine upper failure " + std::to_string(n));
    out.operations.resize(n);
    out.score = stats[0];
    out.cells = stats[1];
    return out;
}
inline i64 free_radius(const dna::Spans& spans, i64 pos, int direction, i64 limit = 256) {
    auto found = std::upper_bound(spans.begin(), spans.end(), pos,
                                  [](i64 p, auto s) { return p < s.start; });
    i64 i = found - spans.begin() - 1;
    if (direction == 1) {
        if (i >= 0 && pos < spans[i].end)
            return 0;
        if (i + 1 < i64(spans.size()))
            limit = std::min(limit, spans[i + 1].start - pos);
    } else {
        if (i >= 0 && spans[i].start == pos)
            --i;
        if (i >= 0)
            limit = std::min(limit, pos - spans[i].end);
    }
    return std::max<i64>(0, limit);
}
inline Value count_values(const std::map<std::string, i64>& counts) {
    auto out = Value::object();
    for (auto& [k, v] : counts)
        out[k] = v;
    return out;
}
struct UpperResult {
    RelationPaths paths;
    Value audit = Value::object();
};
inline UpperResult optimize_upper(const std::string& query, const std::string& target,
                                  const RelationPaths& paths, const Order& order,
                                  const Graph& graph) {
    UpperResult result;
    result.paths = paths;
    std::map<std::string, i64> counts;
    for (auto name :
         {"proposed_tasks", "executed_tasks", "dp_cells", "positive_extensions",
          "input_slice_bases", "skipped_unsupported_ends", "skipped_covered_or_boundary",
          "tasks_budget_unvisited", "tasks_at_budget_limit"})
        counts[name] = 0;
    RelationPaths supported;
    std::vector<i64> supported_indices;
    for (std::size_t i = 0; i < graph.scores.size(); ++i) {
        auto& e = graph.scores[i];
        if (e.valid && e.weighted >= std::log(100.)) {
            supported.push_back(paths[i]);
            supported_indices.push_back(i);
        }
    }
    auto canonical = relation_runs(supported);
    std::map<std::pair<bool, i64>, dna::Spans> lines;
    for (auto& p : canonical.paths)
        lines[{p.reverse, diagonal(p)}].push_back({p.qs, p.qe});
    RelationPaths footprint;
    Value lifecycle;
    if (order.status != "completed")
        lifecycle = Value::object({{"status", "not_run_backbone_unavailable"}});
    else {
        i64 before = 0, after = 0;
        for (auto& p : order.paths) {
            before += p.qe - p.qs;
            auto key = std::make_pair(p.reverse, diagonal(p));
            auto found = lines.find(key);
            if (found == lines.end())
                continue;
            for (auto [start, end] : found->second) {
                i64 a = std::max(start, p.qs), b = std::min(end, p.qe);
                if (a >= b)
                    continue;
                i64 d = key.second;
                footprint.push_back({a, b, p.reverse ? -b - d : a + d, p.reverse ? -a - d : b + d,
                                     p.reverse, std::to_string(b - a) + "M",
                                     "supported-search-boundary"});
                after += b - a;
            }
        }
        lifecycle = Value::object({{"status", "completed"},
                                   {"supported_original_paths", supported.size()},
                                   {"original_backbone_pairs", before},
                                   {"supported_backbone_pairs", after},
                                   {"nonblocking_backbone_pairs", before - after},
                                   {"sequence_support_log_threshold", std::log(100.)},
                                   {"raw_candidates_deleted", 0}});
    }
    std::stable_sort(footprint.begin(), footprint.end(),
                     [](auto& a, auto& b) { return a.qs < b.qs; });
    dna::Spans qspans, tspans;
    for (auto& p : footprint) {
        qspans.push_back({p.qs, p.qe});
        tspans.push_back({p.ts, p.te});
    }
    qspans = dna::coalesce(std::move(qspans));
    tspans = dna::coalesce(std::move(tspans));
    auto supports = [&](i64 q, i64 t, bool reverse) {
        auto found = std::upper_bound(footprint.begin(), footprint.end(), q,
                                      [](i64 q, const RelationPath& p) { return q < p.qs; });
        if (found == footprint.begin())
            return false;
        auto& p = *--found;
        return p.qs <= q && q < p.qe && p.reverse == reverse &&
               t == (reverse ? p.te - 1 - q + p.qs : p.ts + q - p.qs);
    };
    struct Task {
        i64 index, d, qb, tb, qr, tr;
        double evidence;
        i64 grant = 0, linear = 0;
    };
    std::vector<Task> tasks;
    std::set<std::tuple<i64, i64, bool, i64>> seen;
    if (order.status == "completed")
        for (auto index : supported_indices) {
            const auto& p = paths[index];
            for (int direction : {-1, 1}) {
                auto start = p.cigar.find_first_not_of("0123456789");
                char op = direction == -1 ? p.cigar.at(start) : p.cigar.back();
                if (op != '=' && op != 'X' && op != 'M')
                    continue;
                i64 q = direction == -1 ? p.qs : p.qe - 1,
                    t = p.reverse ? (direction == -1 ? p.te - 1 : p.ts)
                                  : (direction == -1 ? p.ts : p.te - 1);
                if (!supports(q, t, p.reverse)) {
                    ++counts["skipped_unsupported_ends"];
                    continue;
                }
                i64 qb = direction == -1 ? p.qs : p.qe, td = p.reverse ? -direction : direction,
                    tb = td == -1 ? p.ts : p.te, qr = free_radius(qspans, qb, direction),
                    tr = free_radius(tspans, tb, td);
                qr = std::min(qr, direction == -1 ? qb : i64(query.size()) - qb);
                tr = std::min(tr, td == -1 ? tb : i64(target.size()) - tb);
                if (!qr || !tr) {
                    ++counts["skipped_covered_or_boundary"];
                    continue;
                }
                if (seen.insert({qb, tb, p.reverse, direction}).second)
                    tasks.push_back(
                        {index, direction, qb, tb, qr, tr, graph.scores[index].weighted});
            }
        }
    std::sort(tasks.begin(), tasks.end(), [](auto& a, auto& b) {
        return std::make_tuple(-std::min(a.qr, a.tr), -a.evidence, a.index, a.d) <
               std::make_tuple(-std::min(b.qr, b.tr), -b.evidence, b.index, b.d);
    });
    counts["proposed_tasks"] = tasks.size();
    auto strings = [&](const Task& task) {
        auto& p = paths[task.index];
        i64 td = p.reverse ? -task.d : task.d;
        auto q = query.substr(task.d == 1 ? task.qb : task.qb - task.qr, task.qr),
             t = target.substr(td == 1 ? task.tb : task.tb - task.tr, task.tr);
        if (task.d == -1)
            std::reverse(q.begin(), q.end());
        if (td == -1)
            std::reverse(t.begin(), t.end());
        if (p.reverse)
            for (auto& c : t)
                if (base(c) >= 0)
                    c = complement(c);
        for (auto* s : {&q, &t}) {
            auto pos = s->find_first_not_of("ACGT");
            if (pos != std::string::npos)
                s->resize(pos);
        }
        return std::make_pair(std::move(q), std::move(t));
    };
    std::vector<Task> planned;
    for (std::size_t i = 0; i < tasks.size(); ++i) {
        if (counts["dp_cells"] >= 1000000) {
            counts["tasks_budget_unvisited"] = tasks.size() - i;
            break;
        }
        auto task = tasks[i];
        counts["input_slice_bases"] += task.qr + task.tr;
        auto [q, t] = strings(task);
        task.grant = std::max<i64>(1, (1000000 - counts["dp_cells"]) / i64(tasks.size() - i));
        auto extension = linear_upper(q, t, task.grant);
        task.linear = extension.cells;
        counts["executed_tasks"]++;
        counts["dp_cells"] += extension.cells;
        counts["tasks_at_budget_limit"] += extension.cells >= task.grant;
        counts["positive_extensions"] += !extension.operations.empty();
        planned.push_back(task);
    }
    std::string planning = order.status != "completed" ? "not_run_backbone_unavailable"
                           : (counts["tasks_budget_unvisited"] || counts["tasks_at_budget_limit"])
                               ? "partial_task_budget"
                               : "completed";
    counts["linear_planning_dp_cells"] = counts["dp_cells"];
    counts["dp_cells"] = counts["positive_extensions"] = counts["tasks_at_budget_limit"] =
        counts["fixed_affine_grants"] = 0;
    struct Addition {
        i64 index;
        std::string left, right;
    };
    std::vector<Addition> additions;
    std::map<i64, std::size_t> addition_index;
    auto audit = Value::array();
    for (auto task : planned) {
        auto [q, t] = strings(task);
        auto e = affine_upper(q, t, task.grant);
        i64 paired = std::count_if(e.operations.begin(), e.operations.end(),
                                   [](char c) { return c == '=' || c == 'X'; });
        bool at_limit = e.cells >= task.grant;
        counts["dp_cells"] += e.cells;
        counts["positive_extensions"] += paired > 0;
        counts["tasks_at_budget_limit"] += at_limit;
        counts["fixed_affine_grants"] += task.grant;
        audit.push(Value::object({{"path_index", task.index},
                                  {"direction", task.d},
                                  {"query_boundary", task.qb},
                                  {"target_boundary", task.tb},
                                  {"query_radius", task.qr},
                                  {"target_radius", task.tr},
                                  {"evidence", task.evidence},
                                  {"budget_grant", task.grant},
                                  {"linear_planning_dp_cells", task.linear},
                                  {"dp_cells", e.cells},
                                  {"at_budget_limit", at_limit},
                                  {"score", e.score},
                                  {"paired_bases", paired}}));
        if (!e.operations.empty()) {
            auto [it, fresh] = addition_index.emplace(task.index, additions.size());
            if (fresh)
                additions.push_back({task.index, {}, {}});
            auto& added = additions[it->second];
            (task.d == -1 ? added.left : added.right) = std::move(e.operations);
        }
    }
    for (auto& a : additions) {
        auto& p = paths[a.index];
        auto qn = [](auto& s) {
            return i64(std::count_if(s.begin(), s.end(), [](char c) { return c != 'D'; }));
        };
        auto tn = [](auto& s) {
            return i64(std::count_if(s.begin(), s.end(), [](char c) { return c != 'I'; }));
        };
        i64 ql = qn(a.left), qr = qn(a.right), tl = tn(a.left), tr = tn(a.right);
        std::reverse(a.left.begin(), a.left.end());
        result.paths.push_back({p.qs - ql, p.qe + qr, p.ts - (p.reverse ? tr : tl),
                                p.te + (p.reverse ? tl : tr), p.reverse,
                                join({cigar(a.left), p.cigar, cigar(a.right)}),
                                "upper-extended-" + std::to_string(a.index)});
    }
    result.audit = Value::object(
        {{"schema_version", "accepted-boundary-affine-upper-1"},
         {"counts", count_values(counts)},
         {"tasks", std::move(audit)},
         {"status", counts["tasks_at_budget_limit"] || counts["tasks_budget_unvisited"]
                        ? "partial_task_budget"
                        : planning},
         {"linear_planning_status", planning},
         {"parameters",
          Value::object({{"max_dp_cells", 1000000},
                         {"radius", 256},
                         {"band", 16},
                         {"xdrop", 30},
                         {"search", "affine"},
                         {"match", 2},
                         {"mismatch", -3},
                         {"gap_open", 4},
                         {"gap_extend", 1},
                         {"scheduling", "recompute_linear_plan_then_affine_fixed_grants"},
                         {"acceptance", "positive_search_no_new_tail_gate"},
                         {"search_mask", "existing_backbone_intersect_sequence_supported_pairs"}})},
         {"budget_scope", "linear planning plus separate affine fixed grants; affine coordinates "
                          "contain three states; not a shared 1M cap"},
         {"limitations", "Old-task coverage only; whole-core sequence filtering may retain "
                         "incorrect tails; not a boundary posterior."},
         {"boundary_lifecycle", std::move(lifecycle)}});
    return result;
}
}  // namespace standalone
