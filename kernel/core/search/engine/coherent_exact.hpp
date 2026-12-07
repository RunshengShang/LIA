#pragma once
#include <engine/post_search.hpp>
#include <optional>
#include <unordered_map>

namespace standalone {
struct CoherentConfig {
    i64 anchor_min_pairs = 32;
    double anchor_identity = .65;
    i64 max_neighbor_distance = 8192, slack = 4, witness_k = 11;
    double independent_margin = std::log(100.), entropy_min = 1.2;
    i64 max_exchange_visits = 20000000;
};
namespace coherent {
using Pairs = std::set<Pair>;
using Geometry = decltype(path_key(RelationPath{}));
inline Pair predecessor(Pair p) {
    --p.q;
    p.t -= p.strand ? -1 : 1;
    return p;
}
inline Pair successor(Pair p) {
    ++p.q;
    p.t += p.strand ? -1 : 1;
    return p;
}
template <class Set> inline bool capacity(const Set& pairs) {
    std::unordered_set<i64> q, t;
    q.reserve(pairs.size());
    t.reserve(pairs.size());
    for (auto p : pairs)
        if (!q.insert(p.q).second || !t.insert(p.t).second)
            return false;
    return true;
}
template <class Set> inline i64 run_count(const Set& pairs) {
    i64 n = 0;
    for (auto p : pairs)
        n += !pairs.count(predecessor(p));
    return n;
}
inline double pair_score(const std::string& q, const std::string& t, Pair p) {
    return lia_native::nucleotide_score(q, t, {p.q, p.t, 'M'}, p.strand != 0, std::log(4 * .65),
                                        std::log(4 * .35 / 3));
}
// Sum pair scores in deterministic coordinate order; acceptance uses a strict
// 1e-9 gain threshold.
inline double objective(const std::string& q, const std::string& t, const Pairs& pairs,
                        double cost) {
    double score = 0.;
    for (auto p : pairs)
        score += pair_score(q, t, p);
    return score - cost * run_count(pairs);
}
inline i64 difference_size(const Pairs& a, const Pairs& b) {
    i64 n = 0;
    for (auto p : a)
        n += !b.count(p);
    return n;
}
inline std::optional<RelationPath> from_columns(const std::vector<lia_native::Column>& cs,
                                                bool reverse, const std::string& id) {
    std::size_t a = 0, b = cs.size();
    lia_native::trim(cs, a, b);
    if (a == b)
        return std::nullopt;
    auto p = lia_native::from_columns(cs, a, b, reverse);
    return RelationPath{p.qs, p.qe, p.ts, p.te, p.reverse, p.cigar, id};
}
template <class Predicate>
inline RelationPaths masked_parts(const RelationPath& p, Predicate predicate) {
    RelationPaths out;
    std::vector<lia_native::Column> current;
    auto emit = [&]() {
        auto part = from_columns(current, p.reverse, "local-block-piece");
        if (part)
            out.push_back(std::move(*part));
        current.clear();
    };
    for (auto c : lia_native::columns(evidence_path(p))) {
        if (lia_native::paired(c.op) && !predicate(c.q, c.t))
            emit();
        else
            current.push_back(c);
    }
    emit();
    return out;
}
inline bool exact_column(const std::string& q, const std::string& t, lia_native::Column c,
                         bool reverse) {
    if (!lia_native::paired(c.op))
        return false;
    char a = lia_native::sequence_at(q, c.q), b = lia_native::sequence_at(t, c.t);
    if (reverse) {
        switch (b) {
        case 'A':
            b = 'T';
            break;
        case 'C':
            b = 'G';
            break;
        case 'G':
            b = 'C';
            break;
        case 'T':
            b = 'A';
            break;
        }
    }
    return (a == 'A' || a == 'C' || a == 'G' || a == 'T') && a == b;
}
inline RelationPaths exact_runs(const std::string& q, const std::string& t,
                                const RelationPaths& paths, i64 minimum) {
    std::map<Geometry, RelationPath> found;
    for (const auto& p : paths) {
        std::vector<lia_native::Column> run;
        std::optional<lia_native::Column> previous;
        auto emit = [&]() {
            auto part = from_columns(run, p.reverse, "coherent-exact");
            if (part)
                found[path_key(*part)] = *part;
        };
        for (auto c : lia_native::columns(evidence_path(p))) {
            bool ok = exact_column(q, t, c, p.reverse),
                 contiguous = !previous ||
                              (c.q == previous->q + 1 && c.t == previous->t + (p.reverse ? -1 : 1));
            if (!ok || !contiguous) {
                emit();
                run.clear();
                previous.reset();
            }
            if (ok) {
                c.op = '=';
                run.push_back(c);
                previous = c;
            }
        }
        emit();
    }
    std::map<std::pair<bool, i64>, RelationPaths> groups;
    for (auto& [key, p] : found)
        groups[{p.reverse, p.reverse ? p.te - 1 + p.qs : p.ts - p.qs}].push_back(p);
    RelationPaths out;
    for (auto& [key, paths_in_group] : groups) {
        std::stable_sort(paths_in_group.begin(), paths_in_group.end(),
                         [](const auto& a, const auto& b) {
                             return std::make_pair(a.qs, -a.qe) < std::make_pair(b.qs, -b.qe);
                         });
        std::optional<RelationPath> merged;
        auto emit = [&]() {
            if (merged && merged->qe - merged->qs >= minimum)
                out.push_back(*merged);
        };
        for (auto p : paths_in_group) {
            if (merged && p.qs <= merged->qe) {
                merged->qe = std::max(merged->qe, p.qe);
                merged->ts = std::min(merged->ts, p.ts);
                merged->te = std::max(merged->te, p.te);
                merged->cigar = std::to_string(merged->qe - merged->qs) + '=';
            } else {
                emit();
                merged = std::move(p);
            }
        }
        emit();
    }
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
        return std::make_pair(-(a.qe - a.qs), path_key(a)) <
               std::make_pair(-(b.qe - b.qs), path_key(b));
    });
    return out;
}
struct Seed {
    i64 q, t;
    std::uint64_t key;
};
inline int dna_base(char c) {
    switch (c) {
    case 'A':
        return 0;
    case 'C':
        return 1;
    case 'G':
        return 2;
    case 'T':
        return 3;
    default:
        return -1;
    }
}
inline std::uint64_t canonical_key(std::string_view word) {
    std::uint64_t f = 0, r = 0;
    std::size_t i = 0;
    for (char c : word) {
        auto n = dna_base(c);
        if (n < 0)
            throw std::logic_error("Invalid exact witness");
        f = (f << 2) | n;
        r |= std::uint64_t(3 - n) << (2 * i++);
    }
    return std::min(f, r);
}
inline std::vector<Seed> matched_seeds(const std::string& q, const std::string& t,
                                       const RelationPath& p, i64 k) {
    std::vector<Seed> out;
    lia_native::Column previous{0, 0, 0};
    bool has_previous = false;
    i64 n = 0;
    for (auto c : lia_native::columns(evidence_path(p))) {
        if (!exact_column(q, t, c, p.reverse)) {
            n = 0;
            has_previous = false;
            continue;
        }
        if (!has_previous || c.q != previous.q + 1 || c.t != previous.t + (p.reverse ? -1 : 1))
            n = 0;
        ++n;
        previous = c;
        has_previous = true;
        if (n >= k) {
            i64 x = c.q - k + 1, y = c.t + (p.reverse ? k - 1 : 1 - k);
            out.push_back({x, y, canonical_key(std::string_view(q).substr(x, k))});
        }
    }
    return out;
}
inline std::unordered_map<std::uint64_t, int>
count_wanted(const std::string& sequence, const std::unordered_set<std::uint64_t>& wanted, i64 k) {
    std::unordered_map<std::uint64_t, int> counts;
    counts.reserve(wanted.size());
    std::uint64_t f = 0, r = 0, mask = (std::uint64_t(1) << (2 * k)) - 1;
    i64 n = 0, shift = 2 * (k - 1);
    for (char c : sequence) {
        int v = dna_base(c);
        if (v < 0) {
            f = r = n = 0;
            continue;
        }
        f = ((f << 2) | v) & mask;
        r = (r >> 2) | (std::uint64_t(3 - v) << shift);
        ++n;
        if (n >= k) {
            auto key = std::min(f, r);
            if (wanted.count(key)) {
                auto& count = counts[key];
                if (count < 2)
                    ++count;
            }
        }
    }
    return counts;
}
struct EvidenceProof {
    bool passed = false;
    double score = 0, threshold = 0, entropy = 0, left = 0, right = 0;
    std::vector<std::array<i64, 2>> witnesses;
    Value value() const {
        auto ws = Value::array();
        for (auto p : witnesses)
            ws.push(Value::array({p[0], p[1]}));
        return Value::object(
            {{"passed", passed},
             {"score", std::isfinite(score) ? Value(score) : Value(nullptr)},
             {"threshold", threshold},
             {"entropy", entropy},
             {"unique_nonoverlapping_witnesses", std::move(ws)},
             {"half_scores", Value::array({left, right})},
             {"interpretation", "whole_piece_sequence_evidence_not_event_probability"}});
    }
};
class IndependentEvidence {
    const std::string& q;
    const std::string& t;
    CoherentConfig config;
    std::map<Geometry, std::vector<Seed>> seeds;
    std::unordered_map<std::uint64_t, int> qcount, tcount;
    std::map<Geometry, EvidenceProof> proofs;
    double threshold;

  public:
    i64 proof_hits = 0, proof_misses = 0;
    IndependentEvidence(const std::string& query, const std::string& target,
                        const RelationPaths& paths, const CoherentConfig& cfg = CoherentConfig())
        : q(query), t(target), config(cfg) {
        if (config.witness_k < 1 || config.witness_k > 31)
            throw std::invalid_argument("Native coherent witness_k must be in [1,31]");
        std::unordered_set<std::uint64_t> wanted;
        for (auto& p : paths) {
            auto key = path_key(p);
            if (!seeds.count(key))
                seeds[key] = matched_seeds(q, t, p, config.witness_k);
            for (auto s : seeds[key])
                wanted.insert(s.key);
        }
        qcount = count_wanted(q, wanted, config.witness_k);
        tcount = count_wanted(t, wanted, config.witness_k);
        threshold = std::log(std::max(1., 2. * q.size() * t.size())) + config.independent_margin;
    }
    const EvidenceProof& proof(const RelationPath& p) {
        auto key = path_key(p);
        auto found = proofs.find(key);
        if (found != proofs.end()) {
            ++proof_hits;
            return found->second;
        }
        ++proof_misses;
        EvidenceProof result;
        result.threshold = threshold;
        auto cs = lia_native::columns(evidence_path(p));
        std::vector<lia_native::Column> paired;
        std::array<i64, 256> counts{};
        std::vector<unsigned char> order;
        for (auto c : cs)
            if (lia_native::paired(c.op)) {
                paired.push_back(c);
                auto letter = static_cast<unsigned char>(lia_native::sequence_at(q, c.q));
                if (!counts[letter])
                    order.push_back(letter);
                ++counts[letter];
            }
        result.score =
            lia_native::column_score(q, t, cs, p.reverse, std::log(4 * .65), std::log(4 * .35 / 3));
        double entropy = 0.;
        for (auto letter : order) {
            double f = double(counts[letter]) / paired.size();
            entropy += f * std::log2(f);
        }
        result.entropy = paired.empty() ? 0. : -entropy;
        auto sit = seeds.find(key);
        std::vector<Seed> computed;
        if (sit == seeds.end())
            computed = matched_seeds(q, t, p, config.witness_k);
        const auto& ss = sit == seeds.end() ? computed : sit->second;
        for (auto s : ss) {
            auto qc = qcount.find(s.key), tc = tcount.find(s.key);
            if (qc == qcount.end() || tc == tcount.end() || qc->second != 1 || tc->second != 1)
                continue;
            if (!result.witnesses.empty() &&
                (s.q - result.witnesses.back()[0] < config.witness_k ||
                 std::abs(s.t - result.witnesses.back()[1]) < config.witness_k))
                continue;
            result.witnesses.push_back({s.q, s.t});
        }
        std::size_t half = paired.size() / 2;
        std::vector<lia_native::Column> left(paired.begin(), paired.begin() + half),
            right(paired.begin() + half, paired.end());
        result.left = lia_native::column_score(q, t, left, p.reverse, std::log(4 * .65),
                                               std::log(4 * .35 / 3));
        result.right = lia_native::column_score(q, t, right, p.reverse, std::log(4 * .65),
                                                std::log(4 * .35 / 3));
        result.passed = result.score >= threshold && result.entropy >= config.entropy_min &&
                        result.witnesses.size() >= 2 &&
                        std::min(result.left, result.right) >= config.independent_margin;
        return proofs.emplace(std::move(key), std::move(result)).first->second;
    }
    Value check(const RelationPath& p) {
        return proof(p).value();
    }
};
struct Occupancy {
    std::unordered_map<i64, Pair> qi, ti;
    explicit Occupancy(const Pairs& selected) {
        qi.reserve(selected.size());
        ti.reserve(selected.size());
        for (auto p : selected) {
            qi[p.q] = p;
            ti[p.t] = p;
        }
    }
    Pairs removed_by(const Pairs& added, const Pairs& proposed) const {
        Pairs removed;
        for (auto p : added) {
            auto a = qi.find(p.q), b = ti.find(p.t);
            if (a != qi.end() && !proposed.count(a->second))
                removed.insert(a->second);
            if (b != ti.end() && !proposed.count(b->second))
                removed.insert(b->second);
        }
        return removed;
    }
    void update(const Pairs& added, const Pairs& removed) {
        for (auto p : removed) {
            qi.erase(p.q);
            ti.erase(p.t);
        }
        for (auto p : added) {
            qi[p.q] = p;
            ti[p.t] = p;
        }
    }
};
struct Delta {
    Pairs added, removed;
    i64 runs = 0;
    double score = 0, gain = 0;
};
inline Delta delta_for(const std::string& q, const std::string& t, const Pairs& selected,
                       const Pairs& proposed, const Occupancy& occupancy, double cost) {
    Delta out;
    std::set_difference(proposed.begin(), proposed.end(), selected.begin(), selected.end(),
                        std::inserter(out.added, out.added.end()));
    out.removed = occupancy.removed_by(out.added, proposed);
    Pairs starts = out.added;
    starts.insert(out.removed.begin(), out.removed.end());
    auto affected = starts;
    for (auto p : affected)
        starts.insert(predecessor(p));
    i64 old_edges = 0, new_edges = 0;
    auto after = [&](Pair p) {
        return proposed.count(p) || (selected.count(p) && !out.removed.count(p));
    };
    for (auto p : starts) {
        old_edges += selected.count(p) && selected.count(successor(p));
        new_edges += after(p) && after(successor(p));
    }
    out.runs = i64(out.added.size()) - i64(out.removed.size()) - (new_edges - old_edges);
    double lost = 0.;
    for (auto p : out.removed)
        lost += pair_score(q, t, p);
    out.score = std::log(4 * .65) * out.added.size() - lost;
    out.gain = out.score - cost * out.runs;
    return out;
}
inline void apply(Pairs& selected, Occupancy& occupancy, const Delta& delta) {
    for (auto p : delta.removed)
        selected.erase(p);
    selected.insert(delta.added.begin(), delta.added.end());
    occupancy.update(delta.added, delta.removed);
}
struct Certified {
    RelationPath path;
    Pairs pairs;
    EvidenceProof proof;
};
inline RelationPaths handover_parts(const RelationPath& left, const RelationPath& right, i64 cut,
                                    bool target_axis) {
    std::vector<lia_native::Column> a, b;
    for (auto c : lia_native::columns(evidence_path(left)))
        if ((target_axis ? c.t : c.q) < cut)
            a.push_back(c);
    for (auto c : lia_native::columns(evidence_path(right)))
        if ((target_axis ? c.t : c.q) >= cut)
            b.push_back(c);
    auto first = from_columns(a, left.reverse, "coherent-handover"),
         second = from_columns(b, right.reverse, "coherent-handover");
    if (!first || !second)
        return {};
    return {*first, *second};
}
inline Value parameters(const CoherentConfig& c, i64 minimum) {
    return Value::object({{"anchor_min_pairs", c.anchor_min_pairs},
                          {"anchor_identity", c.anchor_identity},
                          {"max_neighbor_distance", c.max_neighbor_distance},
                          {"slack", c.slack},
                          {"witness_k", c.witness_k},
                          {"independent_margin", c.independent_margin},
                          {"entropy_min", c.entropy_min},
                          {"max_exchange_visits", c.max_exchange_visits},
                          {"minimum_exact_run", minimum},
                          {"fragmentation_cost", c.independent_margin},
                          {"allow_capacity_loss", false},
                          {"stitch_observed_exact_columns", true}});
}
inline Value supported_graph(const RelationPaths& paths, const Pairs& selected,
                             const std::vector<Certified>& certified) {
    auto alternatives = Value::array();
    RelationPaths graph = paths;
    for (auto& c : certified) {
        auto missing = difference_size(c.pairs, selected);
        if (!missing)
            continue;
        alternatives.push(Value::object({{"path", path_value(c.path)},
                                         {"certificate", c.proof.value()},
                                         {"primary_overlap_pairs", i64(c.pairs.size()) - missing},
                                         {"alternative_pairs", missing}}));
        graph.push_back(c.path);
    }
    return Value::object({{"base_alignments", paths_value(graph)},
                          {"alternatives", std::move(alternatives)},
                          {"interpretation", "independently_sequence_supported_alternatives_not_"
                                             "unique_orthology_or_one_to_one_primary"}});
}
}  // namespace coherent
struct CoherentExact {
    RelationPaths paths;
    Value audit;
};
inline CoherentExact coherent_exact(const std::string& q, const std::string& t,
                                    const RelationPaths& paths, const RelationPaths& raw,
                                    const CoherentConfig& config = CoherentConfig(),
                                    bool paired_exchange = true) {
    using namespace coherent;
    auto selected = pair_set(paths), initial = selected;
    if (!capacity(selected))
        throw std::invalid_argument("Initial selected pairs must be one-to-one on both axes");
    double threshold = std::log(std::max(1., 2. * q.size() * t.size())) + config.independent_margin,
           cost = config.independent_margin;
    i64 minimum = std::max<i64>(2 * config.witness_k, std::ceil(threshold / std::log(4 * .65)));
    auto runs = exact_runs(q, t, raw, minimum);
    IndependentEvidence evidence(q, t, runs, config);
    std::vector<Certified> certified;
    for (auto& p : runs) {
        auto proof = evidence.proof(p);
        if (proof.passed)
            certified.push_back({p, pair_set({p}), std::move(proof)});
    }
    Occupancy occupancy(selected);
    double before = objective(q, t, selected, cost);
    auto audit = Value::array();
    i64 visits = 0, passes = 0, capacity_rejected = 0, exchanges = 0;
    bool exhausted = false;
    while (true) {
        ++passes;
        bool progress = false;
        for (auto& c : certified) {
            if (i64(c.pairs.size()) > config.max_exchange_visits - visits) {
                exhausted = true;
                break;
            }
            visits += c.pairs.size();
            auto delta = delta_for(q, t, selected, c.pairs, occupancy, cost);
            if (delta.added.empty())
                continue;
            if (delta.added.size() < delta.removed.size()) {
                ++capacity_rejected;
                continue;
            }
            if (delta.gain <= 1e-9)
                continue;
            apply(selected, occupancy, delta);
            progress = true;
            ++exchanges;
            audit.push(Value::object({{"path", path_value(c.path)},
                                      {"certificate", c.proof.value()},
                                      {"pass_index", passes},
                                      {"added_pairs", delta.added.size()},
                                      {"removed_pairs", delta.removed.size()},
                                      {"pair_score_gain", delta.score},
                                      {"run_count_change", delta.runs},
                                      {"objective_gain", delta.gain}}));
        }
        if (exhausted || !progress)
            break;
    }
    if (!capacity(selected))
        throw std::logic_error("Coherent single exchange violated capacity");
    double after_single = objective(q, t, selected, cost);
    auto phase = Value::array();
    i64 paired_passes = 0, paired_exchanges = 0;
    bool paired_exhausted = false;
    if (paired_exchange) {
        while (!paired_exhausted) {
            ++paired_passes;
            bool progress = false;
            for (std::size_t i = 0; i < certified.size(); ++i) {
                auto& a = certified[i];
                if (i64(a.pairs.size()) > config.max_exchange_visits - visits) {
                    paired_exhausted = true;
                    break;
                }
                visits += a.pairs.size();
                Pairs missing;
                std::set_difference(a.pairs.begin(), a.pairs.end(), selected.begin(),
                                    selected.end(), std::inserter(missing, missing.end()));
                if (missing.empty())
                    continue;
                auto removed = occupancy.removed_by(missing, a.pairs);
                std::unordered_set<i64> aq, at, stranded_q, stranded_t;
                for (auto p : a.pairs) {
                    aq.insert(p.q);
                    at.insert(p.t);
                }
                for (auto p : removed) {
                    if (!aq.count(p.q))
                        stranded_q.insert(p.q);
                    if (!at.count(p.t))
                        stranded_t.insert(p.t);
                }
                if (stranded_q.empty() && stranded_t.empty())
                    continue;
                for (std::size_t j = 0; j < certified.size(); ++j) {
                    if (i == j)
                        continue;
                    auto& b = certified[j];
                    bool intersects = false;
                    for (auto x : stranded_q)
                        intersects |= b.path.qs <= x && x < b.path.qe;
                    for (auto y : stranded_t)
                        intersects |= b.path.ts <= y && y < b.path.te;
                    if (!intersects)
                        continue;
                    i64 charge = a.pairs.size() + b.pairs.size();
                    if (charge > config.max_exchange_visits - visits) {
                        paired_exhausted = true;
                        break;
                    }
                    visits += charge;
                    bool accepted = false;
                    auto evaluate = [&](const std::string& mode, std::optional<i64> cut,
                                        const RelationPaths& parts) {
                        if (charge > config.max_exchange_visits - visits) {
                            paired_exhausted = true;
                            return;
                        }
                        visits += charge;
                        if (parts.empty())
                            return;
                        auto proofs = Value::array();
                        for (auto& part : parts) {
                            const auto& proof = evidence.proof(part);
                            if (!proof.passed)
                                return;
                            proofs.push(proof.value());
                        }
                        auto proposed = pair_set(parts);
                        if (!capacity(proposed))
                            return;
                        auto delta = delta_for(q, t, selected, proposed, occupancy, cost);
                        if (delta.added.size() < delta.removed.size() || delta.gain <= 1e-9)
                            return;
                        apply(selected, occupancy, delta);
                        progress = accepted = true;
                        ++paired_exchanges;
                        phase.push(
                            Value::object({{"paths", paths_value(parts)},
                                           {"certificates", std::move(proofs)},
                                           {"added_pairs", delta.added.size()},
                                           {"removed_pairs", delta.removed.size()},
                                           {"run_count_change", delta.runs},
                                           {"objective_gain", delta.gain},
                                           {"pass_index", paired_passes},
                                           {"handover_axis", mode},
                                           {"handover_cut", cut ? Value(*cut) : Value(nullptr)}}));
                    };
                    auto parts = masked_parts(b.path, [&](i64 x, i64 y) {
                        return a.pairs.count({x, y, b.path.reverse ? 1 : 0}) ||
                               (!aq.count(x) && !at.count(y));
                    });
                    if (!parts.empty()) {
                        parts.insert(parts.begin(), a.path);
                        evaluate("whole_first", std::nullopt, parts);
                    }
                    for (bool target_axis : {false, true}) {
                        if (accepted || paired_exhausted)
                            break;
                        const RelationPath* left = &a.path;
                        const RelationPath* right = &b.path;
                        auto bounds = [&](const RelationPath& p) {
                            return target_axis ? std::make_pair(p.ts, p.te)
                                               : std::make_pair(p.qs, p.qe);
                        };
                        if (bounds(*right) < bounds(*left))
                            std::swap(left, right);
                        i64 lo = std::max(bounds(*left).first, bounds(*right).first),
                            hi = std::min(bounds(*left).second, bounds(*right).second);
                        if (lo >= hi)
                            continue;
                        for (i64 cut = lo; cut <= hi; ++cut) {
                            if (charge > config.max_exchange_visits - visits) {
                                paired_exhausted = true;
                                break;
                            }
                            evaluate(target_axis ? "target" : "query", cut,
                                     handover_parts(*left, *right, cut, target_axis));
                            if (accepted || paired_exhausted)
                                break;
                        }
                    }
                    if (accepted || paired_exhausted)
                        break;
                }
                if (paired_exhausted)
                    break;
            }
            if (!progress)
                break;
        }
    }
    if (!capacity(selected))
        throw std::logic_error("Coherent paired exchange violated capacity");
    CoherentExact result;
    result.paths = compressed(selected);
    double final = paired_exchange ? objective(q, t, selected, cost) : after_single;
    auto counts = Value::object({{"raw_exact_runs", runs.size()},
                                 {"certified_runs", certified.size()},
                                 {"exchanges", exchanges},
                                 {"passes", passes},
                                 {"visits", visits},
                                 {"budget_exhausted", exhausted || paired_exhausted},
                                 {"added_pairs", difference_size(selected, initial)},
                                 {"removed_pairs", difference_size(initial, selected)},
                                 {"capacity_loss_rejections", capacity_rejected}});
    auto params = parameters(config, minimum);
    auto limitations = Value::array(
        {"Only already discovered ungapped exact runs are certified; divergent gaps retain "
         "previous selection.",
         "Greedy objective improvement is not proof of orthology; repetitive or short exact runs "
         "may remain unresolved.",
         "Supported block graph can contain alternative homologies; never present it as one-to-one "
         "primary.",
         "No annotation, species, gene, engineered origin or LASTZ information is accepted."});
    if (paired_exchange) {
        counts["paired_exchanges"] = paired_exchanges;
        counts["paired_passes"] = paired_passes;
        params["maximum_paths_per_dependency_exchange"] = 2;
        params["enumerate_actual_query_and_target_overlap_handovers"] = true;
        limitations.push("Only two-path dependencies closed; longer cycles may remain. Equal-score "
                         "origin alternatives remain explicitly unresolved.");
    }
    result.audit = Value::object(
        {{"selected",
          Value::object({{"status", "completed"}, {"base_alignments", paths_value(result.paths)}})},
         {"audit", std::move(audit)},
         {"supported_block_graph", supported_graph(result.paths, selected, certified)},
         {"counts", std::move(counts)},
         {"parameters", std::move(params)},
         {"objective_before", before},
         {"objective_after", final},
         {"limitations", std::move(limitations)}});
    if (paired_exchange)
        result.audit["paired_exchange_audit"] = std::move(phase);
    return result;
}
}  // namespace standalone
