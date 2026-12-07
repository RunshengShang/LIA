#pragma once
#include <engine/relation_order.hpp>
#include <unordered_set>

namespace standalone::quality {
struct Config {
    double minimum_log_evidence = std::log(100.);
};
// Validate geometry before ambiguity can short-circuit sequence evidence.
inline void validate_path(const RelationPath& p, std::size_t nq, std::size_t nt) {
    if (p.qs < 0 || p.qe <= p.qs || p.ts < 0 || p.te <= p.ts || std::uint64_t(p.qe) > nq ||
        std::uint64_t(p.te) > nt)
        throw std::invalid_argument("Quality guard path is not positive and in bounds");
    i64 q = 0, t = 0;
    for (std::size_t i = 0; i < p.cigar.size();) {
        i64 n = 0;
        while (i < p.cigar.size() && p.cigar[i] >= '0' && p.cigar[i] <= '9') {
            int d = p.cigar[i++] - '0';
            if (n > (INT64_MAX - d) / 10)
                throw std::overflow_error("Quality guard CIGAR overflow");
            n = 10 * n + d;
        }
        if (!n || i == p.cigar.size())
            throw std::invalid_argument("Invalid quality guard CIGAR");
        char op = p.cigar[i++];
        if (!lia_native::paired(op) && op != 'I' && op != 'D')
            throw std::invalid_argument("Invalid quality guard CIGAR operation");
        if (op != 'D') {
            if (n > p.qe - p.qs - q)
                throw std::invalid_argument("Quality guard CIGAR query overrun");
            q += n;
        }
        if (op != 'I') {
            if (n > p.te - p.ts - t)
                throw std::invalid_argument("Quality guard CIGAR target overrun");
            t += n;
        }
    }
    if (q != p.qe - p.qs || t != p.te - p.ts)
        throw std::invalid_argument("Quality guard CIGAR span mismatch");
}
struct Fragment {
    RelationPath path;
    lia_native::Evidence evidence;
    bool accepted = false, left_shared_anchor = false, right_shared_anchor = false;
};
struct Decision {
    bool accepted = false;
    std::string status;
    lia_native::Evidence source_evidence;
    i64 old_pairs = 0, new_pairs = 0, accepted_new_pairs = 0;
    std::vector<Fragment> fragments;
    Value audit() const {
        auto rows = Value::array();
        for (const auto& f : fragments)
            rows.push(Value::object({{"path", path_value(f.path)},
                                     {"evidence", evidence_value(f.evidence)},
                                     {"accepted", f.accepted},
                                     {"left_shared_anchor", f.left_shared_anchor},
                                     {"right_shared_anchor", f.right_shared_anchor}}));
        return Value::object({{"status", status},
                              {"accepted", accepted},
                              {"old_pairs", old_pairs},
                              {"new_pairs", new_pairs},
                              {"accepted_new_pairs", accepted_new_pairs},
                              {"source_evidence", evidence_value(source_evidence)},
                              {"novel_fragments", std::move(rows)}});
    }
};
class Guard {
    const std::string& query_;
    const std::string& target_;
    Config config_;
    // Column.op stores relative strand here, independent of M/= /X spelling.
    std::unordered_set<lia_native::Column, lia_native::ColumnHash> old_;
    lia_native::GammaCache gamma_;

  public:
    Guard(const std::string& query, const std::string& target, const RelationPaths& old,
          const Config& config = {})
        : query_(query), target_(target), config_(config) {
        if (!std::isfinite(config_.minimum_log_evidence))
            throw std::invalid_argument("Quality evidence threshold must be finite");
        for (const auto& path : old) {
            validate_path(path, query.size(), target.size());
            for (const auto& c : lia_native::columns(evidence_path(path)))
                if (lia_native::paired(c.op))
                    old_.insert({c.q, c.t, path.reverse ? '-' : '+'});
        }
    }
    Decision evaluate(const RelationPath& source) {
        return evaluate(source, [&](i64 q, i64 t, bool reverse) {
            return old_.count({q, t, reverse ? '-' : '+'}) != 0;
        });
    }
    // Dynamic-state entry: predicate receives q, t and relative reverse strand.
    // No full selected-state snapshot or pair-set copy is required.
    template <class Lookup> Decision evaluate(const RelationPath& source, Lookup&& is_old) {
        Decision result;
        validate_path(source, query_.size(), target_.size());
        // This validates the original CIGAR and records why a whole-path score
        // cannot substitute for the evidence carried by the newly added part.
        result.source_evidence =
            lia_native::score_evidence(query_, target_, evidence_path(source), gamma_);
        const auto cs = lia_native::columns(evidence_path(source));
        std::vector<bool> shared(cs.size(), false);
        for (std::size_t i = 0; i < cs.size(); ++i)
            if (lia_native::paired(cs[i].op)) {
                shared[i] = is_old(cs[i].q, cs[i].t, source.reverse);
                if (shared[i])
                    ++result.old_pairs;
                else
                    ++result.new_pairs;
            }
        if (!result.old_pairs && !result.new_pairs) {
            result.status = "no_paired_relations";
            return result;
        }
        auto emit = [&](std::size_t begin, std::size_t end) {
            auto a = begin, b = end;
            lia_native::trim(cs, a, b);
            if (a == b)
                return;
            const auto raw = lia_native::from_columns(cs, a, b, source.reverse);
            Fragment fragment;
            fragment.path = {raw.qs,
                             raw.qe,
                             raw.ts,
                             raw.te,
                             raw.reverse,
                             raw.cigar,
                             source.id + "/novel-" + std::to_string(result.fragments.size())};
            fragment.left_shared_anchor = begin > 0 && shared[begin - 1];
            fragment.right_shared_anchor = end < cs.size() && shared[end];
            fragment.evidence = lia_native::score_evidence(query_, target_, raw, gamma_);
            fragment.accepted = fragment.evidence.valid &&
                                fragment.evidence.weighted >= config_.minimum_log_evidence;
            if (fragment.accepted)
                result.accepted_new_pairs += fragment.evidence.paired;
            result.fragments.push_back(std::move(fragment));
        };
        std::size_t begin = 0;
        for (std::size_t i = 0; i < cs.size(); ++i)
            if (shared[i]) {
                emit(begin, i);
                begin = i + 1;
            }
        emit(begin, cs.size());
        result.accepted = result.accepted_new_pairs == result.new_pairs;
        result.status = !result.new_pairs ? "unchanged_paired_relations"
                        : result.accepted ? "new_pairs_independently_supported"
                                          : "unsupported_novel_fragment";
        return result;
    }
};

struct Filtered {
    RelationPaths paths;
    Value audit;
};
// Complete candidate filter: use before a transaction that must preserve its
// original path as a unit. Rejected candidates do not remove any old relation.
inline Filtered filter_candidates(const std::string& query, const std::string& target,
                                  const RelationPaths& old, const RelationPaths& candidates,
                                  const Config& config = {}) {
    Guard guard(query, target, old, config);
    Filtered out;
    auto rows = Value::array();
    i64 accepted = 0, old_pairs = 0, new_pairs = 0, unsupported = 0;
    for (const auto& p : candidates) {
        auto result = guard.evaluate(p);
        old_pairs += result.old_pairs;
        new_pairs += result.new_pairs;
        unsupported += result.new_pairs - result.accepted_new_pairs;
        if (result.accepted) {
            out.paths.push_back(p);
            ++accepted;
        }
        rows.push(Value::object({{"source", path_value(p)}, {"decision", result.audit()}}));
    }
    out.audit = Value::object(
        {{"schema_version", "independent-novel-markov1-guard-1"},
         {"parameters", Value::object({{"minimum_log_evidence", config.minimum_log_evidence}})},
         {"counts",
          Value::object({{"candidates", candidates.size()},
                         {"accepted_candidates", accepted},
                         {"rejected_candidates", i64(candidates.size()) - accepted},
                         {"old_pairs_with_candidate_multiplicity", old_pairs},
                         {"new_pairs_with_candidate_multiplicity", new_pairs},
                         {"unsupported_new_pairs_with_candidate_multiplicity", unsupported}})},
         {"audit", std::move(rows)},
         {"interpretation",
          "Each new contiguous CIGAR fragment must independently support sequence homology under "
          "the existing Markov1 null; no orthology or real-genome error-rate calibration."},
         {"limitations",
          Value::array({"Conservative discovery criterion can reject short true corrections or "
                        "weak divergent fragments; old mappings are retained.",
                        "Independent homogeneous first-order Markov background does not model "
                        "arbitrary repeats or establish correct copy identity.",
                        "Original full FASTA lengths and original internal gap CIGAR are retained; "
                        "unchanged anchors cannot pay for new evidence."})}});
    return out;
}
// Discovery entry: independently supported islands survive a weak source tail.
// Existing rival, structural and capacity constraints must still be applied.
inline Filtered filter_novel_fragments(const std::string& query, const std::string& target,
                                       const RelationPaths& old, const RelationPaths& candidates,
                                       const Config& config = {}) {
    Guard guard(query, target, old, config);
    Filtered out;
    auto rows = Value::array();
    i64 fragments = 0, rejected = 0;
    for (const auto& source : candidates) {
        auto result = guard.evaluate(source);
        for (auto& fragment : result.fragments) {
            ++fragments;
            if (fragment.accepted)
                out.paths.push_back(fragment.path);
            else
                ++rejected;
        }
        rows.push(Value::object({{"source", path_value(source)}, {"decision", result.audit()}}));
    }
    out.audit = Value::object({{"schema_version", "independent-novel-markov1-fragments-1"},
                               {"minimum_log_evidence", config.minimum_log_evidence},
                               {"counts", Value::object({{"sources", candidates.size()},
                                                         {"fragments", fragments},
                                                         {"accepted_fragments", out.paths.size()},
                                                         {"rejected_fragments", rejected}})},
                               {"audit", std::move(rows)}});
    return out;
}
}  // namespace standalone::quality