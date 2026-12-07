#pragma once
#include <engine/selection.hpp>
namespace standalone {
inline RelationPath relation_path(const ProteinPath& p) {
    return {p.qs, p.qe, p.ts, p.te, p.a != p.b, p.cigar, p.id};
}
inline auto path_key(const RelationPath& p) {
    return std::make_tuple(p.qs, p.qe, p.ts, p.te, p.reverse, p.cigar);
}
inline Value add_translated(const std::string& q, const std::string& t, Selection& s,
                            const std::vector<TerminalPath>& candidates,
                            bool capture_audit = true) {
    const auto before = s.paths.size();
    std::set<decltype(path_key(RelationPath{}))> known;
    for (auto& p : s.paths)
        known.insert(path_key(p));
    auto expanded = s.paths;
    for (auto& row : candidates) {
        auto p = relation_path(row.path);
        if (known.insert(path_key(p)).second)
            expanded.push_back(std::move(p));
    }
    auto added = expanded.size() - before;
    auto audit = Value::object();
    reselect(q, t, s, std::move(expanded), audit, true, capture_audit);
    return Value::object({{"original_candidate_count", before},
                          {"novel_candidate_count", added},
                          {"selection", std::move(audit)}});
}
struct BoundaryWindow {
    std::string query, target;
    i64 qb, tb, qd, td, aq, at, oq, ot;
    bool qamb, tamb, qedge, tedge;
    Value audit;
};
inline BoundaryWindow extract_window(const std::string& q, const std::string& t,
                                     const RelationPath& p, i64 direction, i64 rollback = 24,
                                     i64 flank = 192) {
    auto parts = dna::paired_segments(p);
    i64 count = 0;
    for (auto& r : parts)
        count += r.qe - r.qs;
    if (!count)
        throw std::invalid_argument("No paired anchor");
    i64 k = std::min(rollback, count - 1), wanted = direction == 1 ? count - 1 - k : k, aq = 0,
        at = 0;
    for (auto& r : parts) {
        i64 n = r.qe - r.qs;
        if (wanted >= n) {
            wanted -= n;
            continue;
        }
        aq = r.qs + wanted;
        at = r.reverse ? r.te - 1 - wanted : r.ts + wanted;
        break;
    }
    BoundaryWindow w;
    w.qd = direction;
    w.td = p.reverse ? -direction : direction;
    w.aq = aq;
    w.at = at;
    w.qb = direction == 1 ? aq + 1 : aq;
    w.tb = w.td == 1 ? at + 1 : at;
    w.oq = std::abs((direction == 1 ? p.qe : p.qs) - w.qb);
    w.ot = std::abs((w.td == 1 ? p.te : p.ts) - w.tb);
    i64 qsize = w.oq + flank, tsize = w.ot + flank;
    auto slice = [](const std::string& s, i64 b, i64 n, i64 direction) {
        auto out =
            direction == 1 ? s.substr(b, n) : s.substr(std::max<i64>(0, b - n), std::min(b, n));
        if (direction == -1)
            std::reverse(out.begin(), out.end());
        return out;
    };
    w.query = slice(q, w.qb, qsize, direction);
    w.target = slice(t, w.tb, tsize, w.td);
    if (p.reverse)
        for (char& c : w.target)
            if (base(c) >= 0)
                c = complement(c);
    w.qedge = i64(w.query.size()) < qsize;
    w.tedge = i64(w.target.size()) < tsize;
    auto qs = w.query.find_first_not_of("ACGT"), ts = w.target.find_first_not_of("ACGT");
    w.qamb = qs != std::string::npos;
    w.tamb = ts != std::string::npos;
    if (w.qamb)
        w.query.resize(qs);
    if (w.tamb)
        w.target.resize(ts);
    w.audit = Value::object(
        {{"query_boundary", w.qb},
         {"target_boundary", w.tb},
         {"query_direction", w.qd},
         {"target_direction", w.td},
         {"conditioning_anchor_query", w.aq},
         {"conditioning_anchor_target", w.at},
         {"old_query_boundary_offset", w.oq},
         {"old_target_boundary_offset", w.ot},
         {"query_ambiguous_barrier", w.qamb},
         {"target_ambiguous_barrier", w.tamb},
         {"query_input_edge", w.qedge},
         {"target_input_edge", w.tedge},
         {"query_observed_window_length", w.query.size()},
         {"target_observed_window_length", w.target.size()},
         {"assumptions",
          "Caller supplies anchor; a paired CIGAR column is not proof of correct homology."}});
    return w;
}
inline RelationPath join_extension(const RelationPath& p, const BoundaryWindow& w, std::string ops,
                                   const std::string& id, i64 rollback = 24) {
    i64 qn = std::count_if(ops.begin(), ops.end(), [](char c) { return c != 'D'; }),
        tn = std::count_if(ops.begin(), ops.end(), [](char c) { return c != 'I'; });
    auto core = dna::operations(p.cigar);
    std::vector<i64> paired;
    for (std::size_t i = 0; i < core.size(); ++i)
        if (core[i] != 'I' && core[i] != 'D')
            paired.push_back(i);
    if (paired.empty())
        throw std::invalid_argument("No paired core");
    i64 k = std::min<i64>(rollback, paired.size() - 1);
    core = w.qd == 1 ? core.substr(0, paired[paired.size() - 1 - k] + 1) : core.substr(paired[k]);
    if (w.qd == -1)
        std::reverse(ops.begin(), ops.end());
    return {w.qd == 1 ? p.qs : w.qb - qn,
            w.qd == 1 ? w.qb + qn : p.qe,
            w.td == 1 ? p.ts : w.tb - tn,
            w.td == 1 ? w.tb + tn : p.te,
            p.reverse,
            cigar(w.qd == 1 ? core + ops : ops + core),
            id};
}
inline std::vector<std::string> codon_strings(std::string s, bool reverse, bool start) {
    if (reverse)
        for (char& c : s)
            if (base(c) >= 0)
                c = complement(c);
    std::vector<std::string> out;
    for (std::size_t i = 0; i + 2 < s.size(); i += 3) {
        auto c = s.substr(i, 3);
        if (start)
            std::reverse(c.begin(), c.end());
        out.push_back(std::move(c));
    }
    return out;
}
inline char translation(const std::string& c) {
    return aa(c[0], c[1], c[2]);
}
inline std::vector<i64> motif_ends(const std::vector<std::string>& codons, bool start) {
    std::vector<i64> out;
    for (std::size_t i = 0; i < codons.size(); ++i) {
        auto a = translation(codons[i]);
        if (!a)
            break;
        if (a == '*') {
            if (!start && i)
                out.push_back(i + 1);
            break;
        }
        if (start && codons[i] == "ATG" && i)
            out.push_back(i + 1);
    }
    return out;
}
struct CodonAlignment {
    std::string status, ops;
    i64 cells = 0, score = 0, required = 0;
    Value audit;
};
inline CodonAlignment align_codons(const std::vector<std::string>& q,
                                   const std::vector<std::string>& t, i64 budget) {
    CodonAlignment r;
    r.status = "completed";
    std::string qa, ta;
    for (auto& c : q)
        qa += translation(c);
    for (auto& c : t)
        ta += translation(c);
    if (std::min(q.size(), t.size()) < 2)
        r.status = "short_window";
    else if (std::any_of(qa.begin(), qa.end() - 1, [](char c) { return !c || c == '*'; }) ||
             std::any_of(ta.begin(), ta.end() - 1, [](char c) { return !c || c == '*'; }))
        r.status = "internal_translation_barrier";
    else if ((qa.back() == '*') != (ta.back() == '*'))
        r.status = "unpaired_stop";
    else {
        r.required = (q.size() - 1) * (t.size() - 1);
        if (r.required > budget)
            r.status = "insufficient_complete_DP_grant";
        else {
            r.ops.resize(q.size() + t.size() + 1);
            auto size = lia_bridge(qa.data() + 1, qa.size() - 2, ta.data() + 1, ta.size() - 2,
                                   r.ops.data(), r.ops.size(), &r.score);
            if (size < 0)
                throw std::runtime_error(lia_error());
            r.ops.resize(size);
            r.score += (qa.front() == ta.front() ? 3 : -2) + (qa.back() == ta.back() ? 3 : -2);
            r.cells = r.required;
        }
    }
    auto ops = Value::array();
    for (char op : r.ops)
        ops.push(std::string(1, op));
    r.audit = Value::object({{"status", r.status}, {"ops", std::move(ops)}, {"cells", r.cells}});
    if (r.status == "completed")
        r.audit["score"] = r.score;
    if (r.status == "insufficient_complete_DP_grant")
        r.audit["required_cells"] = r.required;
    return r;
}
inline UpperResult propose_codon_bridges(std::string query, std::string target,
                                         const RelationPaths& paths,
                                         const std::vector<TerminalPath>& typed) {
    for (char& c : query)
        c = upper(c);
    for (char& c : target)
        c = upper(c);
    using Key = decltype(std::make_tuple(path_key(RelationPath{}), i64(0), i64(0)));
    struct Source {
        RelationPath path;
        i64 a, b;
    };
    std::map<Key, Source> unique;
    for (auto& row : typed) {
        auto& s = row.path;
        auto p = relation_path(s);
        if ((p.qe - p.qs) % 3 || (p.te - p.ts) % 3 ||
            (s.a ? i64(query.size()) - p.qe : p.qs) % 3 != s.qf ||
            (s.b ? i64(target.size()) - p.te : p.ts) % 3 != s.tf)
            throw std::invalid_argument("Invalid typed codon geometry");
        unique.emplace(std::make_tuple(path_key(p), s.a, s.b), Source{p, s.a, s.b});
    }
    std::map<std::string, i64> counts = {
        {"input_typed_sources", i64(typed.size())},
        {"unique_sources", i64(unique.size())},
        {"capped_sources", std::max<i64>(0, i64(unique.size()) - 2048)}};
    for (auto name : {"unsupported_sources", "invalid_codon_rollback", "large_windows",
                      "ambiguous_sides", "radius_limited_sides", "motif_nucleotide_reads",
                      "capped_tasks", "duplicate_tasks", "searched", "dp_cells", "budget_unvisited",
                      "incomplete_tasks", "nonpositive_score", "duplicate_paths", "added_paths"})
        counts[name] = 0;
    struct Task {
        RelationPath source;
        bool start;
        i64 source_index;
        BoundaryWindow window;
        std::vector<std::string> qc, tc;
        i64 translation;
    };
    std::vector<Task> tasks;
    std::set<std::tuple<i64, i64, i64, bool, i64, i64, i64, bool>> seen;
    lia_native::GammaCache gamma;
    i64 index = 0;
    for (auto& [key, s] : unique) {
        if (index >= 2048)
            break;
        auto current_index = index++;
        auto& p = s.path;
        auto evidence = lia_native::score_evidence(query, target, evidence_path(p), gamma);
        if (!evidence.valid || evidence.weighted < std::log(100.)) {
            ++counts["unsupported_sources"];
            continue;
        }
        for (bool start : {true, false}) {
            i64 direction = (s.a ? -1 : 1) * (start ? -1 : 1);
            auto w = extract_window(query, target, p, direction);
            if (w.oq % 3 || w.ot % 3 || std::min(w.oq, w.ot) < 3) {
                ++counts["invalid_codon_rollback"];
                continue;
            }
            if (std::max(w.oq, w.ot) >= 256) {
                ++counts["large_windows"];
                continue;
            }
            counts["ambiguous_sides"] += w.qamb || w.tamb;
            auto q = w.query.substr(0, 256), t = w.target.substr(0, 256);
            auto qc = codon_strings(q, s.a, start), tc = codon_strings(t, s.a, start);
            auto qe = motif_ends(qc, start), te = motif_ends(tc, start);
            counts["motif_nucleotide_reads"] += 3 * (qc.size() + tc.size());
            counts["radius_limited_sides"] +=
                i64(q.size()) >= w.oq + 192 || i64(t.size()) >= w.ot + 192;
            for (auto nq : qe)
                for (auto nt : te) {
                    if (3 * nq <= w.oq && 3 * nt <= w.ot)
                        continue;
                    auto identity =
                        std::make_tuple(w.qb, w.tb, direction, p.reverse, nq, nt, s.a, start);
                    if (seen.count(identity)) {
                        ++counts["duplicate_tasks"];
                        continue;
                    }
                    if (tasks.size() >= 4096) {
                        ++counts["capped_tasks"];
                        continue;
                    }
                    seen.insert(identity);
                    tasks.push_back({p, start, current_index, w,
                                     std::vector<std::string>(qc.begin(), qc.begin() + nq),
                                     std::vector<std::string>(tc.begin(), tc.begin() + nt), s.a});
                }
        }
    }
    std::stable_sort(tasks.begin(), tasks.end(), [](auto& a, auto& b) {
        return std::make_tuple(std::max(a.qc.size(), a.tc.size()), a.source_index, !a.start,
                               a.qc.size(), a.tc.size()) <
               std::make_tuple(std::max(b.qc.size(), b.tc.size()), b.source_index, !b.start,
                               b.qc.size(), b.tc.size());
    });
    UpperResult result;
    result.paths = paths;
    std::set<decltype(path_key(RelationPath{}))> known;
    for (auto& p : paths)
        known.insert(path_key(p));
    auto audit = Value::array();
    for (std::size_t ordinal = 0; ordinal < tasks.size(); ++ordinal) {
        i64 grant = (20000000 - counts["dp_cells"]) / i64(tasks.size() - ordinal);
        if (grant < 1) {
            counts["budget_unvisited"] = tasks.size() - ordinal;
            break;
        }
        auto& task = tasks[ordinal];
        auto r = align_codons(task.qc, task.tc, grant);
        ++counts["searched"];
        counts["dp_cells"] += r.cells;
        auto& w = task.window;
        i64 nq = 3 * task.qc.size(), nt = 3 * task.tc.size();
        auto row = Value::object({{"task_index", ordinal},
                                  {"source", path_value(task.source)},
                                  {"side", task.start ? "start" : "stop"},
                                  {"translation_strand", task.translation ? "-" : "+"},
                                  {"window", w.audit},
                                  {"query_window_length", nq},
                                  {"target_window_length", nt},
                                  {"budget_grant", grant},
                                  {"alignment", r.audit},
                                  {"status", r.status}});
        if (r.status != "completed")
            ++counts["incomplete_tasks"];
        else if (r.score <= 0) {
            ++counts["nonpositive_score"];
            row["status"] = "nonpositive_score";
        } else {
            std::string ops;
            i64 qi = 0, ti = 0;
            for (char op : r.ops) {
                if (op == 'M') {
                    for (int j = 0; j < 3; ++j)
                        ops += w.query[3 * qi + j] == w.target[3 * ti + j] ? '=' : 'X';
                } else
                    ops.append(3, op);
                qi += op != 'D';
                ti += op != 'I';
            }
            auto p = join_extension(task.source, w, std::move(ops),
                                    "codon-terminal-" + std::to_string(ordinal));
            if (!known.insert(path_key(p)).second) {
                ++counts["duplicate_paths"];
                row["status"] = "existing_candidate";
            } else {
                result.paths.push_back(p);
                ++counts["added_paths"];
                row["status"] = "new_uncalibrated_candidate";
                row["path"] = path_value(p);
            }
        }
        audit.push(std::move(row));
    }
    bool partial = false;
    for (auto name : {"capped_sources", "capped_tasks", "budget_unvisited", "incomplete_tasks",
                      "large_windows", "radius_limited_sides"})
        partial = partial || counts[name];
    result.audit = Value::object(
        {{"schema_version", "codon-terminal-bridge-1"},
         {"counts", count_values(counts)},
         {"audit", std::move(audit)},
         {"parameters", Value::object({{"radius_nt", 192},
                                       {"rollback_pairs", 24},
                                       {"max_window_nt", 256},
                                       {"max_sources", 2048},
                                       {"max_tasks", 4096},
                                       {"max_dp_cells", 20000000}})},
         {"status", partial ? "partial_bounded_search" : "bounded_search_completed"},
         {"limitations",
          Value::array(
              {"Raw endpoint-conditioned candidates, not boundary calls or calibrated orthology.",
               "24-pair rollback may change; one inner codon retained. Whole-codon indels only, no "
               "introns or frameshifts.",
               "Full local DP inside fixed <=256 nt windows. Original candidates retained; quality "
               "need not be monotone."})}});
    return result;
}
}  // namespace standalone
