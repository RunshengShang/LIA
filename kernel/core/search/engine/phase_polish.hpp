#pragma once
#include <engine/codon_bridge.hpp>
#include <alignment/affine.hpp>
#include <chrono>
#include <climits>
#include <cstdlib>
#include <set>

extern "C" int lia_codon_extend(const char*, int, const char*, int, char*, int, int*);
extern "C" std::int64_t lia_codon_score(const char*, int, const char*, int, const std::int64_t*,
                                        int, std::int64_t*);

namespace standalone {
struct PhaseConfig {
    i64 radius_codons = 128, minimum_seed_pairs = 90;
    double minimum_selected_fraction = .60;
    i64 minimum_protein_score = 30, minimum_gain = 4, max_candidates = 256, max_cells = 4000000;
};
struct PhaseResult {
    RelationPaths paths;
    Value audit;
};

namespace phase_detail {
using Pair = std::tuple<i64, i64, bool>;
using Pairs = std::set<Pair>;
using Index = std::map<i64, Pair>;
inline Pairs pairs(const RelationPaths& paths) {
    Pairs out;
    for (const auto& p : paths) {
        auto hint = out.end();
        dna::runs(p, [&](i64 q, i64 v, i64 n, char op) {
            if (op != '=' && op != 'X' && op != 'M')
                return;
            for (i64 k = 0; k < n; ++k) {
                hint = out.emplace_hint(hint, q + k, p.reverse ? -v - 1 - k : v + k, p.reverse);
                ++hint;
            }
        });
    }
    return out;
}
inline Pairs difference(const Pairs& a, const Pairs& b) {
    Pairs out;
    if (a.size() < b.size() / 16) {
        for (const auto& x : a)
            if (!b.count(x))
                out.insert(out.end(), x);
    } else
        std::set_difference(a.begin(), a.end(), b.begin(), b.end(), std::inserter(out, out.end()));
    return out;
}
inline Pairs intersection(const Pairs& a, const Pairs& b) {
    Pairs out;
    const auto& small = a.size() < b.size() ? a : b;
    const auto& big = a.size() < b.size() ? b : a;
    if (small.size() < big.size() / 16) {
        for (const auto& x : small)
            if (big.count(x))
                out.insert(out.end(), x);
    } else
        std::set_intersection(a.begin(), a.end(), b.begin(), b.end(),
                              std::inserter(out, out.end()));
    return out;
}
inline Value pair_values(const Pairs& pairs) {
    Value out = Value::array();
    for (auto [q, t, s] : pairs)
        out.push(Value::array({q, t, s ? "-" : "+"}));
    return out;
}
inline RelationPaths compress(const Pairs& pairs) {
    RelationPaths out;
    i64 lastq = -2, lastt = -2;
    bool lasts = false;
    for (auto [q, t, s] : pairs) {
        if (!out.empty() && s == lasts && q == lastq + 1 && t == lastt + (s ? -1 : 1)) {
            auto& p = out.back();
            p.qe = q + 1;
            p.ts = std::min(p.ts, t);
            p.te = std::max(p.te, t + 1);
        } else
            out.push_back({q, q + 1, t, t + 1, s, "1M",
                           "structural-representative-" + std::to_string(out.size())});
        lastq = q;
        lastt = t;
        lasts = s;
    }
    for (auto& p : out)
        p.cigar = std::to_string(p.qe - p.qs) + "M";
    return out;
}
inline double entropy(std::string_view seq) {
    if (seq.empty())
        return 0.;
    std::array<i64, 256> counts{};
    std::vector<unsigned char> order;
    for (unsigned char c : seq) {
        if (!counts[c])
            order.push_back(c);
        ++counts[c];
    }
    double total = 0;
    for (auto c : order) {
        double p = double(counts[c]) / seq.size();
        total += p * std::log2(p);
    }
    return -total;
}
inline std::string tail(const std::string& seq, i64 pos, i64 direction, i64 radius) {
    std::string result;
    for (i64 i = 0; i < radius; ++i) {
        i64 at = direction == 1 ? pos + 3 * i : pos - 3 * (i + 1);
        if (at < 0 || at + 3 > i64(seq.size()))
            break;
        const char a = aa(seq[at], seq[at + 1], seq[at + 2]);
        if (!a || a == '*')
            break;
        result.append(seq, at, 3);
    }
    return result;
}
struct Extension {
    std::string ops;
    i64 n, m, score;
};
inline Extension extension(const std::string& q, const std::string& t) {
    if (q.size() / 3 > INT_MAX || t.size() / 3 > INT_MAX)
        throw std::invalid_argument("Codon extension size exceeds native integer range");
    const int n = q.size() / 3, m = t.size() / 3;
    std::string ops(n + m + 1, '\0');
    int ends[3]{};
    int k = lia_codon_extend(q.data(), n, t.data(), m, ops.data(), n + m, ends);
    if (k < 0)
        throw std::runtime_error("Native codon extension failed " + std::to_string(k));
    ops.resize(k);
    return {std::move(ops), ends[0], ends[1], ends[2]};
}
inline Pairs project(const std::string& ops, i64 x, i64 y, i64 direction, bool a, bool b, i64 nq,
                     i64 nt) {
    Pairs out;
    for (char op : ops) {
        if (op == 'M') {
            i64 q0 = direction == 1 ? x : x - 3, t0 = direction == 1 ? y : y - 3;
            for (i64 k = 0; k < 3; ++k)
                out.emplace(a ? nq - 1 - q0 - k : q0 + k, b ? nt - 1 - t0 - k : t0 + k, a != b);
        }
        if (op != 'D')
            x += 3 * direction;
        if (op != 'I')
            y += 3 * direction;
    }
    return out;
}
struct Score {
    i64 score, dna, protein, coherent, broken, pairs;
};
inline Score local_score(const std::string& q, const std::string& t, i64 start, i64 end, bool a,
                         bool b, i64 tf, const Index& byq, i64 nq, i64 nt) {
    if (start < 0 || end < start || end > i64(q.size()) || end - start > INT_MAX ||
        t.size() > INT_MAX)
        throw std::invalid_argument("Invalid local coding interval");
    std::vector<i64> mapping(end - start, -1);
    // With no mapping cells or no stored keys, the initialized -1 mapping
    // already is the complete result. Avoid even the feature-flag lookup.
    if (start < end && !byq.empty()) {
        if (std::getenv("LIA_NO_PHASE_RANGE_FILL") != nullptr) {
            for (i64 x = start; x < end; ++x) {
                auto it = byq.find(a ? nq - 1 - x : x);
                if (it != byq.end() && std::get<2>(it->second) == (a != b)) {
                    auto y = std::get<1>(it->second);
                    mapping[x - start] = b ? nt - 1 - y : y;
                }
            }
        } else {
            // The map key is the queried coordinate; payload query values are not
            // consulted by the original lookup. Preserve that contract exactly.
            const i64 lo = a ? nq - end : start, hi = a ? nq - start : end;
            for (auto it = byq.lower_bound(lo); it != byq.end() && it->first < hi; ++it) {
                if (std::get<2>(it->second) != (a != b))
                    continue;
                const i64 x = a ? nq - 1 - it->first : it->first, y = std::get<1>(it->second);
                mapping[x - start] = b ? nt - 1 - y : y;
            }
        }
    }
    // data() may be null for an empty vector; the native ABI validates pointers.
    i64 empty = -1, stats[5]{};
    i64 score = lia_codon_score(q.data() + start, end - start, t.data(), t.size(),
                                mapping.empty() ? &empty : mapping.data(), tf, stats);
    if (score == INT64_MIN)
        throw std::runtime_error("Invalid local coding score");
    return {score, stats[0], stats[1], stats[2], stats[3], stats[4]};
}
inline Value score_value(const Score& s) {
    return Value::object({{"score", s.score},
                          {"dna", s.dna},
                          {"protein", s.protein},
                          {"coherent_codons", s.coherent},
                          {"broken_codons", s.broken},
                          {"pairs", s.pairs}});
}
inline bool loses_subcodon_coverage(const Pairs& added, const Pairs& removed) {
    if (added.size() >= 3)
        return false;
    for (auto [q, t, s] : removed) {
        bool qcovered = false, tcovered = false;
        for (auto [aq, at, as] : added) {
            qcovered = qcovered || aq == q;
            tcovered = tcovered || at == t;
        }
        if (!qcovered || !tcovered)
            return true;
    }
    return false;
}
inline i64 modulo3(i64 value) {
    auto r = value % 3;
    return r < 0 ? r + 3 : r;
}
}  // namespace phase_detail

inline PhaseResult phase_polish(const std::string& query, const std::string& target,
                                const RelationPaths& input,
                                const std::vector<TerminalPath>& sensitive,
                                const std::vector<TerminalPath>& near,
                                const PhaseConfig& config = {}, bool materialize_details = true) {
    using Pair = phase_detail::Pair;
    using Pairs = phase_detail::Pairs;
    using Index = phase_detail::Index;
    const auto started = std::chrono::steady_clock::now();
    const i64 nq = query.size(), nt = target.size();
    const std::array<std::string, 2> seqs_q = {query, dna::reverse_complement(query)},
                                     seqs_t = {target, dna::reverse_complement(target)};
    Pairs selected = phase_detail::pairs(input), initial = selected, protected_pairs;
    Index qi, ti;
    for (const auto& p : selected) {
        qi[std::get<0>(p)] = p;
        ti[std::get<1>(p)] = p;
    }
    if (qi.size() != selected.size() || ti.size() != selected.size())
        throw std::invalid_argument("Input violates capacity one");
    struct Seed {
        const ProteinPath* p;
        Pairs pairs;
        bool a, b;
        i64 qs, qe, ts, te, common;
    };
    std::vector<Seed> seeds;
    std::set<decltype(path_key(RelationPath{}))> seen;
    std::map<std::string, i64> counts;
    Value audit = materialize_details ? Value::array() : Value{};
    for (const auto* branch : {&sensitive, &near})
        for (const auto& row : *branch) {
            const auto& p = row.path;
            const auto raw = relation_path(p);
            if (!seen.insert(path_key(raw)).second)
                continue;
            const bool a = p.a, b = p.b;
            const i64 qs = a ? nq - p.qe : p.qs, qe = a ? nq - p.qs : p.qe,
                      ts = b ? nt - p.te : p.ts, te = b ? nt - p.ts : p.te;
            if (qs % 3 != p.qf || ts % 3 != p.tf || (qe - qs) % 3 || (te - ts) % 3) {
                ++counts["non_codon_boundary_seed"];
                continue;
            }
            bool invalid_gap = false;
            dna::runs(raw, [&](i64, i64, i64 n, char op) {
                if ((op == 'I' || op == 'D') && n % 3)
                    invalid_gap = true;
            });
            if (invalid_gap) {
                ++counts["non_codon_gap_seed"];
                continue;
            }
            auto pp = phase_detail::pairs({raw}), common = phase_detail::intersection(pp, selected);
            // After terminal completion, path.score stores the parent score; the phase gate uses zero.
            const i64 protein_score =
                (row.additions.empty() || (competitive::enabled && competitive::coding_update))
                    ? p.score
                    : 0;
            if (i64(pp.size()) < config.minimum_seed_pairs ||
                common.size() < config.minimum_selected_fraction * pp.size() ||
                protein_score < config.minimum_protein_score)
                continue;
            if (phase_detail::entropy(std::string_view(seqs_q[a]).substr(qs, qe - qs)) < 1.2)
                continue;
            if (!row.additions.empty() && !(competitive::enabled && competitive::coding_update))
                throw std::invalid_argument(
                    "Eligible phase seed lacks protein_score after terminal motif completion");
            seeds.push_back({&p, std::move(pp), a, b, qs, qe, ts, te, i64(common.size())});
        }
    std::stable_sort(seeds.begin(), seeds.end(), [](const Seed& x, const Seed& y) {
        return std::make_tuple(-x.common, -x.p->score, x.qs, x.ts, x.a, x.b) <
               std::make_tuple(-y.common, -y.p->score, y.qs, y.ts, y.a, y.b);
    });
    std::vector<Seed> resolved;
    for (auto& item : seeds) {
        const auto& p = *item.p;
        bool conflict = false;
        for (const auto& other : resolved) {
            const auto& op = *other.p;
            i64 overlap = std::min(p.qe, op.qe) - std::max(p.qs, op.qs);
            const bool same =
                std::tie(item.a, item.b, p.qf, p.tf) == std::tie(other.a, other.b, op.qf, op.tf);
            if (!same && 2 * overlap >= p.qe - p.qs && op.score >= p.score) {
                conflict = true;
                break;
            }
        }
        if (conflict) {
            ++counts["competing_frame_resolved"];
            continue;
        }
        auto shared = phase_detail::intersection(item.pairs, initial);
        protected_pairs.insert(shared.begin(), shared.end());
        resolved.push_back(std::move(item));
    }
    seeds = std::move(resolved);
    counts["eligible_seeds"] = seeds.size();
    counts["protected_pairs"] = protected_pairs.size();
    using SeenKey = std::tuple<bool, bool, i64, i64, i64, i64, Pairs>;
    std::set<SeenKey> seen_paths;
    i64 admitted = config.max_candidates < 0
                       ? std::max<i64>(0, i64(seeds.size()) + config.max_candidates)
                       : std::min<i64>(seeds.size(), config.max_candidates);
    for (i64 index = 0; index < admitted; ++index) {
        const auto& seed = seeds[index];
        const auto& p = *seed.p;
        const bool a = seed.a, b = seed.b;
        const auto& qsseq = seqs_q[a];
        const auto& tsseq = seqs_t[b];
        Pairs candidate = seed.pairs;
        i64 qlo = seed.qs, qhi = seed.qe, tlo = seed.ts, thi = seed.te;
        for (i64 direction : {-1, 1}) {
            const i64 x = direction == -1 ? seed.qs : seed.qe,
                      y = direction == -1 ? seed.ts : seed.te;
            auto qtail = phase_detail::tail(qsseq, x, direction, config.radius_codons),
                 ttail = phase_detail::tail(tsseq, y, direction, config.radius_codons);
            i64 cells = (qtail.size() / 3) * (ttail.size() / 3);
            // Counter reads do not insert absent keys.
            auto ci = counts.find("cells");
            const i64 prior_cells = ci == counts.end() ? 0 : ci->second;
            if (prior_cells + cells > config.max_cells) {
                ++counts["budget_skipped_tails"];
                continue;
            }
            counts["cells"] += cells;
            ++counts["extension_calls"];
            auto ext = phase_detail::extension(qtail, ttail);
            auto pp = phase_detail::project(ext.ops, x, y, direction, a, b, nq, nt);
            candidate.insert(pp.begin(), pp.end());
            if (direction == -1) {
                qlo -= 3 * ext.n;
                tlo -= 3 * ext.m;
            } else {
                qhi += 3 * ext.n;
                thi += 3 * ext.m;
            }
        }
        if (!seen_paths.emplace(a, b, qlo, qhi, tlo, thi, candidate).second) {
            ++counts["duplicate"];
            continue;
        }
        Index cq;
        for (const auto& v : candidate)
            cq[std::get<0>(v)] = v;
        std::vector<std::pair<i64, i64>> common_codons;
        for (i64 x = qlo; x < qhi; x += 3) {
            std::array<i64, 3> ys{};
            bool shared = true;
            for (i64 k = 0; k < 3; ++k) {
                auto z = a ? nq - 1 - x - k : x + k;
                auto c = cq.find(z), old = qi.find(z);
                if (c == cq.end() || old == qi.end() || c->second != old->second) {
                    shared = false;
                    break;
                }
                auto y = std::get<1>(c->second);
                ys[k] = b ? nt - 1 - y : y;
            }
            if (shared && ys[1] == ys[0] + 1 && ys[2] == ys[0] + 2)
                common_codons.emplace_back(x, ys[0]);
        }
        std::vector<i64> cuts = {qlo};
        std::vector<std::pair<i64, i64>> run;
        auto emit_cut = [&]() {
            if (run.size() >= 3)
                cuts.push_back(run[run.size() / 2].first);
        };
        for (auto item : common_codons) {
            if (!run.empty() &&
                item != std::make_pair(run.back().first + 3, run.back().second + 3)) {
                emit_cut();
                run.clear();
            }
            run.push_back(item);
        }
        emit_cut();
        cuts.push_back(qhi);
        std::sort(cuts.begin(), cuts.end());
        cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
        for (std::size_t cut = 1; cut < cuts.size(); ++cut) {
            const i64 left = cuts[cut - 1], right = cuts[cut], lo = a ? nq - right : left,
                      hi = a ? nq - left : right;
            Pairs part, old;
            for (const auto& v : candidate)
                if (lo <= std::get<0>(v) && std::get<0>(v) < hi)
                    part.insert(v);
            for (auto it = qi.lower_bound(lo); it != qi.end() && it->first < hi; ++it)
                old.insert(it->second);
            auto added = phase_detail::difference(part, old),
                 removed = phase_detail::difference(old, part);
            if (added.empty()) {
                ++counts["unchanged"];
                continue;
            }
            auto row = materialize_details
                           ? Value::object({{"candidate_id", p.id},
                                            {"query_interval", Value::array({lo, hi})},
                                            {"translation_strands",
                                             Value::array({a ? "-" : "+", b ? "-" : "+"})},
                                            {"frames", Value::array({p.qf, p.tf})},
                                            {"added_pairs", added.size()},
                                            {"removed_pairs", removed.size()}})
                           : Value{};
            bool external = false;
            Index partq;
            for (const auto& v : part) {
                auto it = ti.find(std::get<1>(v));
                if (it != ti.end() &&
                    !(lo <= std::get<0>(it->second) && std::get<0>(it->second) < hi))
                    external = true;
                partq[std::get<0>(v)] = v;
            }
            bool broken_anchor = false;
            for (const auto& v : removed) {
                if (!protected_pairs.count(v))
                    continue;
                auto replacement = partq.find(std::get<0>(v));
                if (replacement == partq.end()) {
                    const i64 oriented = a ? nq - 1 - std::get<0>(v) : std::get<0>(v),
                              codon = oriented - phase_detail::modulo3(oriented - p.qf);
                    bool full = true;
                    for (i64 k = 0; k < 3; ++k)
                        if (partq.count(a ? nq - 1 - codon - k : codon + k))
                            full = false;
                    if (full)
                        continue;
                    broken_anchor = true;
                    break;
                }
                const auto& r = replacement->second;
                const i64 delta = std::get<1>(r) - std::get<1>(v);
                if (std::get<2>(r) != std::get<2>(v) || std::abs(delta) > 24 || delta % 3) {
                    broken_anchor = true;
                    break;
                }
            }
            std::string status;
            if (external)
                status = "external_mapping_preserved";
            else if (std::any_of(old.begin(), old.end(),
                                 [&](const Pair& v) { return std::get<2>(v) != (a != b); }))
                status = "structural_strand_preserved";
            else if (broken_anchor)
                status = "translated_anchor_preserved";
            else if (part.size() < old.size())
                status = "paired_coverage_preserved";
            else {
                const auto before = phase_detail::local_score(qsseq, tsseq, left, right, a, b, p.tf,
                                                              qi, nq, nt),
                           after = phase_detail::local_score(qsseq, tsseq, left, right, a, b, p.tf,
                                                             partq, nq, nt);
                if (materialize_details) {
                    row["before"] = phase_detail::score_value(before);
                    row["after"] = phase_detail::score_value(after);
                    row["gain"] = after.score - before.score;
                }
                if (after.score - before.score < config.minimum_gain)
                    status = "codon_evidence_not_improved";
                else if (after.coherent < before.coherent)
                    status = "coding_correspondence_preserved";
                else if (after.dna < before.dna &&
                         phase_detail::loses_subcodon_coverage(added, removed))
                    status = "subcodon_coverage_preserved";
                else {
                    status = "accepted";
                    if (materialize_details) {
                        row["removed"] = phase_detail::pair_values(removed);
                        row["added"] = phase_detail::pair_values(added);
                    }
                    for (const auto& v : removed) {
                        qi.erase(std::get<0>(v));
                        ti.erase(std::get<1>(v));
                        selected.erase(v);
                    }
                    for (const auto& v : added) {
                        qi[std::get<0>(v)] = v;
                        ti[std::get<1>(v)] = v;
                        selected.insert(v);
                    }
                }
            }
            ++counts[status];
            if (materialize_details) {
                row["status"] = status;
                audit.push(std::move(row));
            }
        }
    }
    if (qi.size() != selected.size() || ti.size() != selected.size())
        throw std::logic_error("Capacity one regression");
    counts["added_pairs"] = phase_detail::difference(selected, initial).size();
    counts["removed_pairs"] = phase_detail::difference(initial, selected).size();
    PhaseResult out;
    out.paths = phase_detail::compress(selected);
    // Preserve all counts for direct callers and differential validation.
    if (!materialize_details) {
        out.audit = Value::object({{"counts", count_values(counts)}});
        return out;
    }
    out.audit = Value::object(
        {{"parameters",
          Value::object({{"radius_codons", config.radius_codons},
                         {"minimum_seed_pairs", config.minimum_seed_pairs},
                         {"minimum_selected_fraction", config.minimum_selected_fraction},
                         {"minimum_protein_score", config.minimum_protein_score},
                         {"minimum_gain", config.minimum_gain},
                         {"max_candidates", config.max_candidates},
                         {"max_cells", config.max_cells}})},
         {"counts", count_values(counts)},
         {"audit", std::move(audit)},
         {"seconds",
          std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count()},
         {"objective", "Local DNA affine score plus codon amino-acid evidence; existing translated "
                       "anchors and total paired count preserved; no annotation input"},
         {"limitations", Value::array({"Coding orientation is inferred from selected-supported "
                                       "translation candidates, not a known gene annotation.",
                                       "Bounded tails stop at stop/ambiguous codons; no intron or "
                                       "true-frameshift inference in this candidate."})}});
    return out;
}
}  // namespace standalone
