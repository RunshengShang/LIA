#pragma once
#include <engine/thread_object.hpp>
#include <engine/coherent_exact.hpp>
#include <chrono>
#include <optional>
#include <unordered_map>

namespace standalone {
namespace coherent_fast_detail {
inline LIA_THREAD_OBJECT(profile, std::map<std::string, double>{});
inline double stamp() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
        .count();
}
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
    static const double match = std::log(4 * .65), mismatch = std::log(4 * .35 / 3);
    return lia_native::nucleotide_score(q, t, {p.q, p.t, 'M'}, p.strand != 0, match, mismatch);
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
    // A linear merge is wasteful for a tiny candidate versus the full genome.
    // Both paths compute exactly the same cardinality.
    i64 n = 0;
    if (a.size() < b.size() / 16) {
        for (auto p : a)
            n += !b.count(p);
        return n;
    }
    auto j = b.begin();
    for (auto p : a) {
        while (j != b.end() && *j < p)
            ++j;
        n += (j == b.end() || !(*j == p));
    }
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
    std::vector<EvidencePath> inputs;
    inputs.reserve(paths.size());
    for (const auto& p : paths)
        inputs.push_back(
            {p.qs, p.qe, p.ts, p.te, p.reverse ? -1 : 1, p.cigar.data(), i64(p.cigar.size())});
    std::unique_ptr<RankResult> native(static_cast<RankResult*>(lia_exact_runs(
        q.data(), q.size(), t.data(), t.size(), inputs.data(), inputs.size(), minimum)));
    if (!native)
        throw std::runtime_error(lia_error());
    RelationPaths out;
    out.reserve(native->paths.size());
    for (const auto& p : native->paths)
        out.push_back({p.qs, p.qe, p.ts, p.te, p.strand != 1, std::to_string(p.qe - p.qs) + "=",
                       "coherent-exact"});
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
    EvidencePath input{
        p.qs, p.qe, p.ts, p.te, p.reverse ? -1 : 1, p.cigar.data(), i64(p.cigar.size())};
    std::unique_ptr<Matched> native(static_cast<Matched*>(
        lia_matched_seeds(q.data(), q.size(), t.data(), t.size(), &input, k)));
    if (!native)
        throw std::runtime_error(lia_error());
    std::vector<Seed> out;
    out.reserve(native->seeds.size());
    for (auto s : native->seeds)
        out.push_back({s.q, s.t, s.key});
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
    std::vector<double> exact_score;
    std::vector<std::array<i64, 4>> prefix, next_base;
    std::vector<i64> next_unique;
    std::map<std::pair<bool, i64>, std::vector<std::pair<i64, i64>>> observed;
    bool observed_exact(const RelationPath& p) const {
        i64 n = p.qe - p.qs;
        if (n <= 0 || p.te - p.ts != n || p.cigar != std::to_string(n) + "=")
            return false;
        auto it = observed.find({p.reverse, p.reverse ? p.te - 1 + p.qs : p.ts - p.qs});
        if (it == observed.end())
            return false;
        for (auto [a, b] : it->second)
            if (a <= p.qs && p.qe <= b)
                return true;
        return false;
    }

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
        i64 longest = 0;
        for (auto& p : paths) {
            longest = std::max(longest, p.qe - p.qs);
            observed[{p.reverse, p.reverse ? p.te - 1 + p.qs : p.ts - p.qs}].push_back(
                {p.qs, p.qe});
        }
        exact_score.resize(longest + 1);
        const double match = std::log(4 * .65);
        for (i64 n = 1; n <= longest; ++n)
            exact_score[n] = exact_score[n - 1] + match;
        prefix.resize(q.size() + 1);
        next_base.resize(q.size() + 1);
        next_base.back().fill(q.size());
        for (std::size_t i = 0; i < q.size(); ++i) {
            prefix[i + 1] = prefix[i];
            int b = dna_base(q[i]);
            if (b >= 0)
                ++prefix[i + 1][b];
        }
        for (i64 i = i64(q.size()) - 1; i >= 0; --i) {
            next_base[i] = next_base[i + 1];
            int b = dna_base(q[i]);
            if (b >= 0)
                next_base[i][b] = i;
        }
        next_unique.assign(q.size() + 1, q.size());
        for (auto& [key, ss] : seeds)
            for (auto s : ss)
                if (qcount[s.key] == 1 && tcount[s.key] == 1)
                    next_unique[s.q] = s.q;
        for (i64 i = i64(q.size()) - 1; i >= 0; --i)
            next_unique[i] = std::min(next_unique[i], next_unique[i + 1]);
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
        if (observed_exact(p)) {
            i64 n = p.qe - p.qs;
            result.score = exact_score[n];
            result.left = exact_score[n / 2];
            result.right = exact_score[n - n / 2];
            std::array<std::pair<i64, int>, 4> order;
            for (int b = 0; b < 4; ++b)
                order[b] = {next_base[p.qs][b], b};
            std::sort(order.begin(), order.end());
            double entropy = 0.;
            for (auto [pos, b] : order)
                if (pos < p.qe) {
                    double f = double(prefix[p.qe][b] - prefix[p.qs][b]) / n;
                    entropy += f * std::log2(f);
                }
            result.entropy = -entropy;
            for (i64 x = next_unique[p.qs]; x <= p.qe - config.witness_k;
                 x = next_unique[x + config.witness_k])
                result.witnesses.push_back({x, p.reverse ? p.te - 1 - x + p.qs : p.ts + x - p.qs});
            result.passed = result.score >= threshold && result.entropy >= config.entropy_min &&
                            result.witnesses.size() >= 2 &&
                            std::min(result.left, result.right) >= config.independent_margin;
            return proofs.emplace(std::move(key), std::move(result)).first->second;
        }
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
    std::vector<Pair> byq;
    std::vector<i64> byt;
    explicit Occupancy(const Pairs& selected, std::size_t nq = 0, std::size_t nt = 0) {
        for (auto p : selected) {
            nq = std::max(nq, std::size_t(p.q + 1));
            nt = std::max(nt, std::size_t(p.t + 1));
        }
        byq.assign(nq, {-1, -1, -1});
        byt.assign(nt, -1);
        for (auto p : selected) {
            byq[p.q] = p;
            byt[p.t] = p.q;
        }
    }
    bool contains(Pair p) const {
        return p.q >= 0 && std::size_t(p.q) < byq.size() && byq[p.q] == p;
    }
    bool capacity_matches(const Pairs& pairs) const {
        for (auto p : pairs)
            if (!contains(p) || byt[p.t] != p.q)
                return false;
        return true;
    }
    Pairs removed_by(const Pairs& added, const Pairs& proposed) const {
        Pairs removed;
        for (auto p : added) {
            auto a = byq[p.q];
            i64 x = byt[p.t];
            if (a.q >= 0 && !proposed.count(a))
                removed.insert(a);
            if (x >= 0 && !proposed.count(byq[x]))
                removed.insert(byq[x]);
        }
        return removed;
    }
    template <class Added, class Removed> void update(const Added& added, const Removed& removed) {
        for (auto p : removed) {
            byq[p.q] = {-1, -1, -1};
            byt[p.t] = -1;
        }
        for (auto p : added) {
            byq[p.q] = p;
            byt[p.t] = p.q;
        }
    }
};
// Reused generation-tagged coordinate indexes avoid allocating a tree node for
// every paired column of every overlap cut. A generation records one proposal.
struct DensePairs {
    std::vector<Pair> byq, rows;
    std::vector<std::uint64_t> qgeneration, tgeneration;
    std::uint64_t generation = 0;
    bool valid = true;
    DensePairs(std::size_t nq, std::size_t nt) : byq(nq), qgeneration(nq), tgeneration(nt) {
    }
    void reset() {
        ++generation;
        rows.clear();
        valid = true;
    }
    bool count(Pair p) const {
        return p.q >= 0 && std::size_t(p.q) < byq.size() && qgeneration[p.q] == generation &&
               byq[p.q] == p;
    }
    void add(Pair p) {
        if (qgeneration[p.q] == generation) {
            if (!(byq[p.q] == p))
                valid = false;
            return;
        }
        // An identical pair already returned through the query check above.
        // A target seen with this new query therefore belongs to another query.
        if (tgeneration[p.t] == generation)
            valid = false;
        qgeneration[p.q] = generation;
        byq[p.q] = p;
        tgeneration[p.t] = generation;
        rows.push_back(p);
    }
    void assign(const RelationPaths& paths) {
        reset();
        for (auto& p : paths)
            dna::runs(p, [&](i64 q, i64 v, i64 n, char op) {
                if (op == 'I' || op == 'D')
                    return;
                for (i64 i = 0; i < n; ++i)
                    add({q + i, p.reverse ? -v - 1 - i : v + i, p.reverse ? 1 : 0});
            });
    }
};
struct DenseDelta {
    std::vector<Pair> added;
    i64 runs = 0;
    double score = 0, gain = 0;
};
template <class Rows, class Contains>
inline DenseDelta indexed_delta(const std::string& q, const std::string& t, const Rows& rows,
                                Contains contains, const Occupancy& occupancy, DensePairs& removed,
                                double cost) {
    DenseDelta out;
    removed.reset();
    out.added.reserve(rows.size());
    for (auto p : rows)
        if (!occupancy.contains(p))
            out.added.push_back(p);
    for (auto p : out.added) {
        auto a = occupancy.byq[p.q];
        i64 x = occupancy.byt[p.t];
        if (a.q >= 0 && !contains(a))
            removed.add(a);
        if (x >= 0 && !contains(occupancy.byq[x]))
            removed.add(occupancy.byq[x]);
    }
    i64 old_edges = 0, new_edges = 0;
    auto added = [&](Pair p) { return contains(p) && !occupancy.contains(p); };
    auto after = [&](Pair p) {
        return contains(p) || (occupancy.contains(p) && !removed.count(p));
    };
    for (auto p : removed.rows) {
        old_edges += occupancy.contains(successor(p));
        auto prev = predecessor(p);
        old_edges += occupancy.contains(prev) && !removed.count(prev);
    }
    for (auto p : out.added) {
        new_edges += after(successor(p));
        auto prev = predecessor(p);
        new_edges += after(prev) && !added(prev);
    }
    out.runs = i64(out.added.size()) - i64(removed.rows.size()) - (new_edges - old_edges);
    std::sort(removed.rows.begin(), removed.rows.end());
    double lost = 0.;
    for (auto p : removed.rows)
        lost += pair_score(q, t, p);
    out.score = std::log(4 * .65) * out.added.size() - lost;
    out.gain = out.score - cost * out.runs;
    return out;
}

inline DenseDelta dense_delta(const std::string& q, const std::string& t,
                              const DensePairs& proposed, const Occupancy& occupancy,
                              DensePairs& removed, double cost) {
    return indexed_delta(
        q, t, proposed.rows, [&](Pair p) { return proposed.count(p); }, occupancy, removed, cost);
}

// Certified runs are contiguous, oriented, and contain only paired columns.
// Their interval gives exact membership even for predecessors at either end.
inline bool run_contains(const RelationPath& run, Pair p) {
    if (p.q < run.qs || p.q >= run.qe || bool(p.strand) != run.reverse)
        return false;
    const auto offset = p.q - run.qs;
    return p.t == (run.reverse ? run.te - 1 - offset : run.ts + offset);
}

struct Delta {
    Pairs added, removed;
    i64 runs = 0;
    double score = 0, gain = 0;
};
inline Delta delta_for(const std::string& q, const std::string& t, const Pairs& selected,
                       const Pairs& proposed, const Occupancy& occupancy, double cost) {
    Delta out;
    for (auto p : proposed)
        if (!occupancy.contains(p))
            out.added.insert(p);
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
struct Certified {
    RelationPath path;
    Pairs pairs;
    EvidenceProof proof;
};
inline RelationPaths handover_parts(const RelationPath& left, const RelationPath& right, i64 cut,
                                    bool target_axis) {
    auto exact = [](const RelationPath& p) {
        return p.qe - p.qs == p.te - p.ts && p.cigar == std::to_string(p.qe - p.qs) + "=";
    };
    if (!exact(left) || !exact(right))
        return coherent::handover_parts(left, right, cut, target_axis);
    auto clip = [&](const RelationPath& p, bool below) -> std::optional<RelationPath> {
        i64 qs = p.qs, qe = p.qe;
        if (!target_axis) {
            if (below)
                qe = std::min(qe, cut);
            else
                qs = std::max(qs, cut);
        } else if (!p.reverse) {
            if (below)
                qe = std::min(qe, p.qs + cut - p.ts);
            else
                qs = std::max(qs, p.qs + cut - p.ts);
        } else {
            if (below)
                qs = std::max(qs, p.qs + p.te - cut);
            else
                qe = std::min(qe, p.qs + p.te - cut);
        }
        if (qs >= qe)
            return std::nullopt;
        return RelationPath{qs,
                            qe,
                            p.reverse ? p.te - qe + p.qs : p.ts + qs - p.qs,
                            p.reverse ? p.te - qs + p.qs : p.ts + qe - p.qs,
                            p.reverse,
                            std::to_string(qe - qs) + "=",
                            "coherent-handover"};
    };
    auto a = clip(left, true), b = clip(right, false);
    if (!a || !b)
        return {};
    return {*a, *b};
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
}  // namespace coherent_fast_detail

inline CoherentExact coherent_exact_fast(const std::string& q, const std::string& t,
                                         const RelationPaths& paths, const RelationPaths& raw,
                                         const CoherentConfig& config = CoherentConfig(),
                                         bool paired_exchange = true,
                                         bool materialize_details = true) {
    using namespace coherent_fast_detail;
    profile.clear();
    auto clock = stamp();
    auto mark = [&](const char* key) {
        auto now = stamp();
        profile[key] = now - clock;
        clock = now;
    };
    const bool cached_index = std::getenv("LIA_NO_COHERENT_COORDINATE_INDEX") == nullptr;
    auto selected = pair_set(paths);
    const std::vector<Pair> initial(selected.begin(), selected.end());
    for (auto p : selected)
        if (p.q < 0 || p.t < 0 || std::size_t(p.q) >= q.size() || std::size_t(p.t) >= t.size())
            throw std::invalid_argument("Initial selected pair outside sequence");
    Occupancy occupancy(selected, q.size(), t.size());
    auto verify_capacity = [&] {
        return cached_index ? occupancy.capacity_matches(selected) : capacity(selected);
    };
    if (!verify_capacity())
        throw std::invalid_argument("Initial selected pairs must be one-to-one on both axes");
    double threshold = std::log(std::max(1., 2. * q.size() * t.size())) + config.independent_margin,
           cost = config.independent_margin;
    i64 minimum = std::max<i64>(2 * config.witness_k, std::ceil(threshold / std::log(4 * .65)));
    mark("initial");
    auto runs = exact_runs(q, t, raw, minimum);
    mark("exact_runs");
    IndependentEvidence evidence(q, t, runs, config);
    std::vector<Certified> certified;
    for (auto& p : runs) {
        auto proof = evidence.proof(p);
        if (proof.passed)
            certified.push_back({p, pair_set({p}), std::move(proof)});
    }
    mark("evidence");
    DensePairs dense_proposed(q.size(), t.size()), dense_removed(q.size(), t.size());
    auto measure_objective = [&] {
        if (!cached_index)
            return objective(q, t, selected, cost);
        if (!materialize_details)
            return 0.;
        double score = 0.;
        i64 runs = 0;
        const Pair* previous = nullptr;
        for (const auto& p : selected) {
            // Capacity one and query order imply that the immediate predecessor
            // is the only possible adjacent query coordinate.
            score += pair_score(q, t, p);
            runs += !previous || !(*previous == predecessor(p));
            previous = &p;
        }
        return score - cost * runs;
    };
    double before = measure_objective();
    auto audit = materialize_details ? Value::array() : Value{};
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
            auto consider = [&](const auto& delta, const auto& removed) {
                if (delta.added.empty())
                    return;
                if (delta.added.size() < removed.size()) {
                    ++capacity_rejected;
                    return;
                }
                if (delta.gain <= 1e-9)
                    return;
                for (auto p : removed)
                    selected.erase(p);
                selected.insert(delta.added.begin(), delta.added.end());
                occupancy.update(delta.added, removed);
                progress = true;
                ++exchanges;
                if (materialize_details)
                    audit.push(Value::object({{"path", path_value(c.path)},
                                              {"certificate", c.proof.value()},
                                              {"pass_index", passes},
                                              {"added_pairs", delta.added.size()},
                                              {"removed_pairs", removed.size()},
                                              {"pair_score_gain", delta.score},
                                              {"run_count_change", delta.runs},
                                              {"objective_gain", delta.gain}}));
            };
            if (cached_index) {
                auto delta = indexed_delta(
                    q, t, c.pairs, [&](Pair p) { return run_contains(c.path, p); }, occupancy,
                    dense_removed, cost);
                consider(delta, dense_removed.rows);
            } else {
                const auto delta = delta_for(q, t, selected, c.pairs, occupancy, cost);
                consider(delta, delta.removed);
            }
        }
        if (exhausted || !progress)
            break;
    }
    if (!verify_capacity())
        throw std::logic_error("Coherent single exchange violated capacity");
    mark("single");
    double after_single = measure_objective();
    auto phase = materialize_details ? Value::array() : Value{};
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
                for (auto p : a.pairs)
                    if (!occupancy.contains(p))
                        missing.insert(p);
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
                        std::vector<const EvidenceProof*> checked;
                        for (auto& part : parts) {
                            const auto& proof = evidence.proof(part);
                            if (!proof.passed)
                                return;
                            checked.push_back(&proof);
                        }
                        dense_proposed.assign(parts);
                        if (!dense_proposed.valid)
                            return;
                        auto delta =
                            dense_delta(q, t, dense_proposed, occupancy, dense_removed, cost);
                        if (delta.added.size() < dense_removed.rows.size() || delta.gain <= 1e-9)
                            return;
                        for (auto p : dense_removed.rows)
                            selected.erase(p);
                        selected.insert(delta.added.begin(), delta.added.end());
                        occupancy.update(delta.added, dense_removed.rows);
                        progress = accepted = true;
                        ++paired_exchanges;
                        if (materialize_details) {
                            auto proofs = Value::array();
                            for (auto proof : checked)
                                proofs.push(proof->value());
                            phase.push(Value::object(
                                {{"paths", paths_value(parts)},
                                 {"certificates", std::move(proofs)},
                                 {"added_pairs", delta.added.size()},
                                 {"removed_pairs", dense_removed.rows.size()},
                                 {"run_count_change", delta.runs},
                                 {"objective_gain", delta.gain},
                                 {"pass_index", paired_passes},
                                 {"handover_axis", mode},
                                 {"handover_cut", cut ? Value(*cut) : Value(nullptr)}}));
                        }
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
    if (!verify_capacity())
        throw std::logic_error("Coherent paired exchange violated capacity");
    mark("paired");
    profile["proof_hits"] = evidence.proof_hits;
    profile["proof_misses"] = evidence.proof_misses;
    CoherentExact result;
    result.paths = compressed(selected);
    double final = paired_exchange ? measure_objective() : after_single;
    std::size_t unchanged = 0;
    auto original = initial.begin();
    for (auto p : selected) {
        while (original != initial.end() && *original < p)
            ++original;
        unchanged += original != initial.end() && *original == p;
    }
    auto counts = Value::object({{"raw_exact_runs", runs.size()},
                                 {"certified_runs", certified.size()},
                                 {"exchanges", exchanges},
                                 {"passes", passes},
                                 {"visits", visits},
                                 {"budget_exhausted", exhausted || paired_exhausted},
                                 {"added_pairs", selected.size() - unchanged},
                                 {"removed_pairs", initial.size() - unchanged},
                                 {"capacity_loss_rejections", capacity_rejected}});
    // These counts control fast anchor rescue and are exported by finish_fast.
    // Coordinate bounds and capacity are already checked against the matching index.
    if (!materialize_details) {
        if (paired_exchange) {
            counts["paired_exchanges"] = paired_exchanges;
            counts["paired_passes"] = paired_passes;
        }
        result.audit = Value::object({{"counts", std::move(counts)}});
        return result;
    }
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
