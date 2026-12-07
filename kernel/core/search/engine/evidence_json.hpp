#pragma once
#include <scoring/evidence.hpp>
inline void evidence_json(Json& j, const lia_native::Evidence& e, bool iid = false) {
    j.object();
    j.boolean("valid", e.valid);
    if (!e.valid) {
        j.string("reason", e.reason);
        j.end();
        return;
    }
    j.string("null_model", iid ? "iid" : "markov1");
    j.number("paired_bases", e.paired);
    j.number("matching_bases", e.matching);
    j.key("alternative_log_probability");
    j.real(e.alternative);
    j.key("null_log_likelihood_upper_bound");
    j.real(e.null_upper);
    j.key("path_log_prior");
    j.real(e.prior);
    j.number("search_opportunities", e.opportunities);
    j.key("log_search_weighted_evidence");
    j.real(e.weighted);
    j.string("interpretation", "model_conditional_evidence_not_orthology_probability");
    j.end();
}
