#pragma once
#include <engine/quality_guard.hpp>

namespace standalone {
// Apply after the original discovery/rival gate. Reserve retained coordinates
// in original order BEFORE scoring, so capacity clipping cannot borrow the
// evidence of columns that will be discarded. Internal gaps remain unchanged.
inline RelationPaths qualify_novel(const std::string& q, const std::string& t,
                                   const RelationPaths& old, const RelationPaths& candidates,
                                   Value& report, bool capture_audit) {
    RelationPaths out;
    auto rows = Value::array();
    i64 fragments = 0, rejected = 0, new_pairs = 0, accepted_pairs = 0;
    if (!candidates.empty()) {
        std::unordered_set<i64> usedq, usedt;
        for (const auto& p : old)
            for (auto c : lia_native::columns(evidence_path(p)))
                if (lia_native::paired(c.op)) {
                    usedq.insert(c.q);
                    usedt.insert(c.t);
                }
        quality::Guard guard(q, t, {});
        for (const auto& source : candidates) {
            std::vector<lia_native::Column> pending;
            auto emit = [&]() {
                std::size_t a = 0, b = pending.size();
                lia_native::trim(pending, a, b);
                if (a < b) {
                    auto raw = lia_native::from_columns(pending, a, b, source.reverse);
                    RelationPath fragment{raw.qs,      raw.qe,    raw.ts,   raw.te,
                                          raw.reverse, raw.cigar, source.id};
                    auto decision = guard.evaluate(fragment);
                    ++fragments;
                    new_pairs += decision.new_pairs;
                    accepted_pairs += decision.accepted_new_pairs;
                    if (decision.accepted) {
                        out.push_back(fragment);
                        for (std::size_t i = a; i < b; ++i)
                            if (lia_native::paired(pending[i].op)) {
                                usedq.insert(pending[i].q);
                                usedt.insert(pending[i].t);
                            }
                    } else
                        ++rejected;
                    if (capture_audit)
                        rows.push(Value::object({{"source", path_value(source)},
                                                 {"retained_fragment", path_value(fragment)},
                                                 {"decision", decision.audit()}}));
                }
                pending.clear();
            };
            for (auto c : lia_native::columns(evidence_path(source))) {
                if (lia_native::paired(c.op) && (usedq.count(c.q) || usedt.count(c.t)))
                    emit();
                else
                    pending.push_back(c);
            }
            emit();
        }
    }
    report = Value::object({{"sources", candidates.size()},
                            {"novel_fragments", fragments},
                            {"accepted_fragments", out.size()},
                            {"rejected_fragments", rejected},
                            {"candidate_new_pairs_with_multiplicity", new_pairs},
                            {"accepted_new_pairs_with_multiplicity", accepted_pairs},
                            {"minimum_log_evidence", std::log(100.)}});
    if (capture_audit)
        report["audit"] = std::move(rows);
    return out;
}
}  // namespace standalone