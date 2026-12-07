#pragma once
#include <engine/protein_extend_fast.hpp>
#include <optional>
#include <sstream>

namespace standalone {
using Budget = fast::Budget;
using Codons = fast::Codons;
using fast::extend;
using fast::get;
using fast::project;
inline std::string cigar(std::string_view operations) {
    std::string result;
    char previous = 0;
    i64 n = 0;
    for (char op : operations) {
        if (previous == op)
            ++n;
        else {
            if (n)
                result += std::to_string(n) + previous;
            previous = op;
            n = 1;
        }
    }
    if (n)
        result += std::to_string(n) + previous;
    return result;
}
inline std::string join(std::initializer_list<std::string> parts) {
    std::string out;
    char previous = 0;
    i64 count = 0;
    for (const auto& part : parts)
        for (std::size_t i = 0; i < part.size();) {
            i64 n = 0;
            while (i < part.size() && part[i] >= '0' && part[i] <= '9')
                n = 10 * n + part[i++] - '0';
            if (i == part.size())
                throw std::logic_error("Incomplete native CIGAR");
            char op = part[i++];
            if (previous == op)
                count += n;
            else {
                if (count)
                    out += std::to_string(count) + previous;
                previous = op;
                count = n;
            }
        }
    if (count)
        out += std::to_string(count) + previous;
    return out;
}
struct ProteinPath {
    std::string id, cigar, protein_cigar, pilot_cigar;
    i64 qs, qe, ts, te, a, b, qf, tf, score, seed_count, keys, work_used, local_budget;
    bool stops = false, continued = false, sensitive = false;
    i64 continuation_rounds = 0, continuation_work_used = 0;
};
struct ProteinResult {
    std::vector<ProteinPath> paths;
    std::map<std::string, i64> counts, breakdown;
    std::vector<std::array<i64, 6>> rounds;
    std::string stop_reason;
};
inline std::string candidate_id(std::size_t index) {
    std::ostringstream out;
    out << "translated-local-" << std::setfill('0') << std::setw(5) << index + 1;
    return out.str();
}
inline ProteinResult refine_translated(const std::string& query, const std::string& target,
                                       const ExactHits& discovery, bool indexed_query) {
    Codons codons(query.data(), query.size(), target.data(), target.size());
    Budget work{1000000};
    struct Seed {
        std::array<i64, 9> coordinates;
        u64 amino;
    };
    std::vector<Seed> accepted;
    i64 visited = 0, rejected = 0;
    for (const auto& hit : discovery.hits) {
        if (work.used >= work.limit / 4 || !work.charge("seed_record_visits"))
            break;
        ++visited;
        const auto& q = indexed_query ? hit.own : hit.other;
        const auto& t = indexed_query ? hit.other : hit.own;
        i64 qs = q.strand ? i64(query.size()) - q.end : q.start,
            ts = t.strand ? i64(target.size()) - t.end : t.start;
        bool valid = qs % 3 == q.frame && ts % 3 == t.frame;
        u64 key = hit.key;
        if (!valid) {
            ++rejected;
            continue;
        }
        for (i64 i = 0; i < 8; ++i) {
            Codon qc{}, tc{};
            bool qok = get(codons, 0, q.strand, qs + 3 * i, work, qc),
                 tok = get(codons, 1, t.strand, ts + 3 * i, work, tc);
            if (!work.charge("seed_amino_acid_pair_checks") || !qok || !tok || !qc.amino ||
                qc.amino == '*' || qc.amino != tc.amino ||
                aa_id(qc.amino) != int((key >> (5 * (7 - i))) & 31)) {
                valid = false;
                break;
            }
        }
        if (valid)
            accepted.push_back(
                {{q.strand, t.strand, q.frame, t.frame, qs - ts, qs, qs + 24, ts, ts + 24}, key});
        else
            ++rejected;
    }
    std::sort(accepted.begin(), accepted.end(), [](const Seed& a, const Seed& b) {
        return std::tie(a.coordinates, a.amino) < std::tie(b.coordinates, b.amino);
    });
    struct Group {
        std::array<i64, 5> key;
        i64 qs, qe, ts, te, seed_count;
        std::set<u64> keys;
    };
    std::vector<Group> groups;
    for (const auto& seed : accepted) {
        const auto& c = seed.coordinates;
        std::array<i64, 5> key = {c[0], c[1], c[2], c[3], c[4]};
        if (!groups.empty() && groups.back().key == key && c[5] <= groups.back().qe) {
            auto& g = groups.back();
            g.qe = std::max(g.qe, c[6]);
            g.te = std::max(g.te, c[8]);
            ++g.seed_count;
            g.keys.insert(seed.amino);
        } else
            groups.push_back({key, c[5], c[6], c[7], c[8], 1, {seed.amino}});
    }
    std::sort(groups.begin(), groups.end(), [](const Group& a, const Group& b) {
        return std::make_tuple(a.qs - a.qe, -i64(a.keys.size()), a.key, a.qs) <
               std::make_tuple(b.qs - b.qe, -i64(b.keys.size()), b.key, b.qs);
    });
    const i64 merged = groups.size(), capped = std::max<i64>(0, merged - 512);
    if (groups.size() > 512)
        groups.resize(512);
    ProteinResult result;
    auto& counts = result.counts;
    counts = {{"input_seed_hits", i64(discovery.hits.size())},
              {"verified_seed_hits", i64(accepted.size())},
              {"rejected_seed_hits", rejected},
              {"unvisited_seed_hits", i64(discovery.hits.size()) - visited},
              {"merged_seed_corridors", merged},
              {"capped_corridors", capped},
              {"failed_core_projection", 0},
              {"identical_paths_deduplicated", 0}};
    using Identity = std::tuple<i64, i64, i64, i64, bool, i64, i64, i64, i64, std::string>;
    std::set<Identity> identities;
    for (std::size_t index = 0; index < groups.size(); ++index) {
        const auto& g = groups[index];
        Budget local{(work.limit - work.used) / i64(groups.size() - index)};
        int a = g.key[0], b = g.key[1];
        i64 qs = g.qs, qe = g.qe, ts = g.ts, te = g.te;
        std::string core_ops((qe - qs) / 3, '=');
        auto core = project(codons, a, b, qs, ts, core_ops, local);
        if (!core) {
            ++counts["failed_core_projection"];
            work.add(local);
            continue;
        }
        std::string left_ops, right_ops, left_nt, right_nt;
        i64 score = 3 * core_ops.size();
        for (int direction : {-1, 1}) {
            Budget extension{(local.limit - local.used) / 3};
            auto [ops, extension_score] =
                fast::extend_fast(codons, a, b, direction == -1 ? qs : qe,
                                  direction == -1 ? ts : te, direction, extension);
            local.add(extension);
            i64 qdelta = 3 * std::count_if(ops.begin(), ops.end(), [](char c) { return c != 'D'; }),
                tdelta = 3 * std::count_if(ops.begin(), ops.end(), [](char c) { return c != 'I'; });
            if (direction == -1)
                std::reverse(ops.begin(), ops.end());
            auto projected = project(codons, a, b, direction == -1 ? qs - qdelta : qe,
                                     direction == -1 ? ts - tdelta : te, ops, local);
            if (projected) {
                score += extension_score;
                if (direction == -1) {
                    qs -= qdelta;
                    ts -= tdelta;
                    left_ops = ops;
                    left_nt = *projected;
                } else {
                    qe += qdelta;
                    te += tdelta;
                    right_ops = ops;
                    right_nt = *projected;
                }
            }
        }
        auto operations = left_nt + *core + right_nt;
        Codon qc{}, tc{};
        bool qok = get(codons, 0, a, qe, local, qc), tok = get(codons, 1, b, te, local, tc);
        if (a)
            std::reverse(operations.begin(), operations.end());
        ProteinPath p{candidate_id(index),
                      cigar(operations),
                      cigar(left_ops + core_ops + right_ops),
                      {},
                      a ? i64(query.size()) - qe : qs,
                      a ? i64(query.size()) - qs : qe,
                      b ? i64(target.size()) - te : ts,
                      b ? i64(target.size()) - ts : te,
                      a,
                      b,
                      g.key[2],
                      g.key[3],
                      score,
                      g.seed_count,
                      i64(g.keys.size()),
                      local.used,
                      local.limit,
                      qok && tok && qc.amino == '*' && tc.amino == '*'};
        Identity identity{p.qs, p.qe, p.ts, p.te, p.a != p.b, p.a, p.b, p.qf, p.tf, p.cigar};
        if (identities.insert(identity).second)
            result.paths.push_back(std::move(p));
        else
            ++counts["identical_paths_deduplicated"];
        work.add(local);
    }
    i64 cache = 0;
    for (const auto& c : codons.cache)
        cache += c.size();
    counts["cached_codons"] = cache;
    counts["retained_candidate_paths"] = result.paths.size();
    counts["work_used"] = work.used;
    counts["work_limit"] = work.limit;
    result.breakdown = work.counts;
    return result;
}
inline ProteinResult continue_paths(const std::string& query, const std::string& target,
                                    ProteinResult result) {
    const i64 used = result.counts.at("work_used");
    Budget work{1000000 - used};
    Codons codons(query.data(), query.size(), target.data(), target.size());
    auto& paths = result.paths;
    std::vector<std::size_t> active(paths.size());
    std::iota(active.begin(), active.end(), 0);
    std::sort(active.begin(), active.end(), [&](auto a, auto b) {
        return std::make_tuple(paths[a].qs - paths[a].qe, paths[a].id) <
               std::make_tuple(paths[b].qs - paths[b].qe, paths[b].id);
    });
    for (int round = 0; round < 4; ++round) {
        if (active.empty() || work.used >= work.limit)
            break;
        std::vector<std::size_t> next, starved_paths;
        i64 round_start = work.used, added = 0, extended = 0;
        for (std::size_t slot = 0; slot < active.size(); ++slot) {
            auto index = active[slot];
            auto& p = paths[index];
            const auto old_cigar = p.cigar;
            const i64 available = work.limit - work.used;
            Budget local{
                std::min(available, std::max<i64>(75, available / i64(active.size() - slot)))};
            i64 qs = p.a ? i64(query.size()) - p.qe : p.qs,
                qe = p.a ? i64(query.size()) - p.qs : p.qe,
                ts = p.b ? i64(target.size()) - p.te : p.ts,
                te = p.b ? i64(target.size()) - p.ts : p.te;
            std::string nt[2], protein[2];
            bool grew = false, starved = false;
            i64 score = 0;
            for (int direction :
                 (round % 2 ? std::array<int, 2>{1, -1} : std::array<int, 2>{-1, 1})) {
                Budget extension{(local.limit - local.used) / 3};
                if (extension.limit < 25)
                    starved = true;
                auto [ops, improvement] =
                    fast::extend_fast(codons, p.a, p.b, direction == -1 ? qs : qe,
                                      direction == -1 ? ts : te, direction, extension);
                local.add(extension);
                if (ops.empty())
                    continue;
                i64 qdelta =
                        3 * std::count_if(ops.begin(), ops.end(), [](char c) { return c != 'D'; }),
                    tdelta =
                        3 * std::count_if(ops.begin(), ops.end(), [](char c) { return c != 'I'; });
                if (direction == -1)
                    std::reverse(ops.begin(), ops.end());
                auto projected = project(codons, p.a, p.b, direction == -1 ? qs - qdelta : qe,
                                         direction == -1 ? ts - tdelta : te, ops, local);
                if (!projected)
                    continue;
                if (p.a)
                    std::reverse(projected->begin(), projected->end());
                int side = direction == 1;
                nt[side] = cigar(*projected);
                protein[side] = cigar(ops);
                if (direction == -1) {
                    qs -= qdelta;
                    ts -= tdelta;
                } else {
                    qe += qdelta;
                    te += tdelta;
                }
                grew = true;
                score += improvement;
                added += 3 * std::count_if(ops.begin(), ops.end(),
                                           [](char c) { return c == '=' || c == 'X'; });
            }
            if (grew) {
                ++extended;
                p.cigar = join({nt[p.a ? 1 : 0], p.cigar, nt[p.a ? 0 : 1]});
                p.protein_cigar = join({protein[0], p.protein_cigar, protein[1]});
                p.score += score;
                p.qs = p.a ? i64(query.size()) - qe : qs;
                p.qe = p.a ? i64(query.size()) - qs : qe;
                p.ts = p.b ? i64(target.size()) - te : ts;
                p.te = p.b ? i64(target.size()) - ts : te;
                if (p.pilot_cigar.empty())
                    p.pilot_cigar = old_cigar;
                p.continuation_rounds = round + 1;
            }
            if (starved)
                starved_paths.push_back(index);
            else if (grew)
                next.push_back(index);
            Codon qc{}, tc{};
            bool qok = get(codons, 0, p.a, qe, local, qc), tok = get(codons, 1, p.b, te, local, tc);
            p.stops = qok && tok && qc.amino == '*' && tc.amino == '*';
            p.continued = true;
            p.continuation_work_used += local.used;
            work.add(local);
        }
        result.rounds.push_back({round + 1, i64(active.size()), extended, i64(starved_paths.size()),
                                 added, work.used - round_start});
        active = std::move(starved_paths);
        active.insert(active.end(), next.begin(), next.end());
    }
    auto& counts = result.counts;
    counts["work_used"] = used + work.used;
    counts["pilot_work_used"] = used;
    counts["continuation_work_used"] = work.used;
    counts["unused_work"] = work.limit - work.used;
    result.stop_reason = work.used >= work.limit ? "budget_exhausted"
                         : active.empty()        ? "no_extendable_paths"
                                                 : "round_cap";
    for (const auto& [k, v] : work.counts)
        result.breakdown[k] += v;
    return result;
}
inline void protein_path_json(Json& j, const ProteinPath& p, bool wrap = true,
                              bool parent = false) {
    if (wrap)
        j.object();
    j.string("candidate_id", p.id);
    j.string("evidence_type", "protein_seed_anchored_codon_alignment_candidate");
    j.boolean("orthology_assigned", false);
    j.number("query_start", p.qs);
    j.number("query_end", p.qe);
    j.number("target_start", p.ts);
    j.number("target_end", p.te);
    j.string("strand", p.a == p.b ? "+" : "-");
    j.string("query_translation_strand", p.a ? "-" : "+");
    j.string("target_translation_strand", p.b ? "-" : "+");
    j.number("query_frame", p.qf);
    j.number("target_frame", p.tf);
    j.string("cigar", p.cigar);
    j.string(parent ? "parent_protein_cigar_oriented" : "protein_cigar_oriented", p.protein_cigar);
    j.number(parent ? "parent_protein_score" : "protein_score", p.score);
    if (!p.sensitive) {
        j.number("seed_count", p.seed_count);
        j.number("distinct_seed_keys", p.keys);
    }
    j.boolean("actual_terminal_stop_pair_observed_not_aligned", p.stops);
    if (!p.sensitive) {
        j.number("work_used", p.work_used);
        j.number("local_budget", p.local_budget);
    }
    if (p.continued)
        j.number("continuation_work_used", p.continuation_work_used);
    if (p.continuation_rounds) {
        j.number("continuation_rounds", p.continuation_rounds);
        j.string("pilot_cigar", p.pilot_cigar);
    }
    if (wrap)
        j.end();
}
inline void protein_json(Json& j, const ProteinResult& result, bool continued) {
    j.object();
    j.string("schema_version",
             continued ? "translated-continuation-1" : "translated-codon-refinement-prototype-1");
    j.key("parameters");
    j.object();
    j.number("max_total_work", 1000000);
    j.number("max_candidates", 512);
    j.number("band", 8);
    j.number("radius_codons", 256);
    j.number("xdrop", 20);
    if (continued)
        j.number("continuation_max_rounds", 4);
    j.end();
    j.string("interpretation", continued ? "Extended competing local candidates, not complete CDS "
                                           "or primary orthology; raw pair evidence preserved."
                                         : "Competing local codon alignment candidates; not "
                                           "primary orthology or final CDS recall.");
    j.key("counts");
    j.object();
    for (const auto& [k, v] : result.counts)
        j.number(k, v);
    j.key("work_breakdown");
    j.object();
    for (const auto& [k, v] : result.breakdown)
        j.number(k, v);
    j.end();
    if (continued) {
        j.string("continuation_stop_reason", result.stop_reason);
        j.key("continuation_rounds");
        j.array();
        for (auto r : result.rounds) {
            j.object();
            int i = 0;
            for (auto name : {"round", "scheduled_paths", "extended_paths", "budget_starved_paths",
                              "added_paired_bases_with_candidate_multiplicity", "work_used"})
                j.number(name, r[i++]);
            j.end();
        }
        j.end();
    }
    j.end();
    j.key("alignments");
    j.array();
    for (const auto& p : result.paths)
        protein_path_json(j, p);
    j.end();
    j.end();
}
}  // namespace standalone
