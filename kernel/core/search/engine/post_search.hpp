#pragma once
#include <engine/regional.hpp>
#include <engine/candidate_recovery.hpp>
#include <engine/timing.hpp>
#include <optional>
namespace standalone {
inline RelationPaths context_filter(const std::string& q, const std::string& t,
                                    const RelationPaths& old, const RelationPaths& extras) {
    struct Context {
        std::vector<std::array<i64, 4>> byq, byt;
        std::vector<i64> qs, qe, ts, te;
    };
    Context contexts[2];
    for (auto& p : old) {
        if (p.qe - p.qs < 32)
            continue;
        i64 paired = 0, matches = 0;
        dna::runs(p, [&](i64 x, i64 v, i64 n, char op) {
            if (op == 'I' || op == 'D')
                return;
            for (i64 i = 0; i < n; ++i) {
                char tb = t[p.reverse ? -v - 1 - i : v + i];
                if (p.reverse && base(tb) >= 0)
                    tb = complement(tb);
                matches += q[x + i] == tb;
                ++paired;
            }
        });
        if (paired < 32 || double(matches) / paired < .65)
            continue;
        contexts[p.reverse].byq.push_back({p.qs, p.qe, p.reverse ? i64(t.size()) - p.te : p.ts,
                                           p.reverse ? i64(t.size()) - p.ts : p.te});
    }
    for (auto& c : contexts) {
        std::sort(c.byq.begin(), c.byq.end());
        c.byt = c.byq;
        std::stable_sort(c.byt.begin(), c.byt.end(), [](auto& a, auto& b) { return a[2] < b[2]; });
        for (auto p : c.byq) {
            c.qs.push_back(p[0]);
            c.qe.push_back(p[1]);
        }
        for (auto p : c.byt) {
            c.ts.push_back(p[2]);
            c.te.push_back(p[3]);
        }
    }
    auto rejects = [&](i64 x, i64 y, bool reverse) {
        if (reverse)
            y = t.size() - 1 - y;
        auto& c = contexts[reverse];
        for (bool swap : {false, true}) {
            auto& anchors = swap ? c.byt : c.byq;
            auto& starts = swap ? c.ts : c.qs;
            auto& ends = swap ? c.te : c.qe;
            i64 u = swap ? y : x, v = swap ? x : y,
                i = std::upper_bound(ends.begin(), ends.end(), u) - ends.begin() - 1,
                j = std::upper_bound(starts.begin(), starts.end(), u) - starts.begin();
            if (i < 0 || j >= i64(anchors.size()))
                continue;
            auto left = anchors[i], right = anchors[j];
            i64 gap_left = u - left[swap ? 3 : 1], gap_right = right[swap ? 2 : 0] - u,
                low = left[swap ? 1 : 3], high = right[swap ? 0 : 2];
            if (std::max(gap_left, gap_right) > 8192 || std::min(gap_left, gap_right) < 0 ||
                low > high)
                continue;
            if (!(low - 4 <= v && v < high + 4))
                return true;
        }
        return false;
    };
    RelationPaths out;
    for (auto& p : extras) {
        std::vector<lia_native::Column> current;
        auto emit = [&]() {
            std::size_t a = 0, b = current.size();
            lia_native::trim(current, a, b);
            if (a < b) {
                auto r = lia_native::from_columns(current, a, b, p.reverse);
                out.push_back({r.qs, r.qe, r.ts, r.te, r.reverse, r.cigar,
                               "context-checked-" + std::to_string(out.size())});
            }
            current.clear();
        };
        for (auto c : lia_native::columns(evidence_path(p))) {
            if (lia_native::paired(c.op) && rejects(c.q, c.t, p.reverse))
                emit();
            else
                current.push_back(c);
        }
        emit();
    }
    return out;
}
struct LocalImprovement {
    RelationPaths paths;
    Value audit;
};
inline LocalImprovement local_improve(const std::string& q, const std::string& t,
                                      const RelationPaths& paths) {
    std::vector<RankRun> pp, paired;
    for (auto& p : paths) {
        pp.push_back({p.qs, p.qe, p.ts, p.te, p.reverse ? -1 : 1});
        for (auto& r : dna::paired_segments(p))
            paired.push_back({r.qs, r.qe, r.ts, r.te, r.reverse ? -1 : 1});
    }
    std::unique_ptr<LocalResult> result(static_cast<LocalResult*>(
        lia_local_exchange(q.data(), q.size(), t.data(), t.size(), pp.data(), pp.size(),
                           paired.data(), paired.size())));
    if (!result)
        throw std::runtime_error(lia_error());
    LocalImprovement out;
    for (auto p : result->paths)
        out.paths.push_back({p.qs, p.qe, p.ts, p.te, p.strand != 1,
                             std::to_string(p.qe - p.qs) + "M",
                             "structural-representative-" + std::to_string(out.paths.size())});
    auto audit = Value::array();
    for (auto r : result->audit)
        audit.push(Value::object(
            {{"window", Value::array({r.a, r.b, r.c, r.d, r.strand == 0 ? "+" : "-"})},
             {"old_score", r.old_score},
             {"new_score", r.new_score},
             {"added_pairs", r.added},
             {"removed_pairs", r.removed}}));
    auto counts = Value::object();
    std::size_t i = 0;
    for (auto name : {"proposals", "cells", "exchanges", "added_pairs", "removed_pairs"})
        counts[name] = result->counts[i++];
    out.audit = Value::object({{"paths", paths_value(out.paths)},
                               {"counts", std::move(counts)},
                               {"audit", std::move(audit)}});
    return out;
}
struct PostSearch {
    RelationPaths raw, local;
    Value audit;
};
inline Value search_value(const SearchResult& result) {
    return Value::object(
        {{"raw", paths_value(result.raw)}, {"counts", count_values(result.counts)}});
}
inline PostSearch post_search(const std::string& q, const std::string& t, const Selection& core,
                              Timings& timings, bool audit = true, bool independent = false,
                              bool recover = false, unsigned threads = 1) {
    PostSearch out;
    Value g1, g2, g3, g4;
    CandidateRecovery recovery;
    const RelationPaths* baseline = &core.representative.paths;
    if (recover) {
        recovery = recover_discovered(q, t, *baseline, core.paths, audit);
        baseline = &recovery.paths;
    }
    SearchResult regional, coarse, gaps;
    RelationPaths gate1, gate2, gate3, first, second, prior;
    std::optional<FrozenSelection> frozen;
    timings.run("post_regional", [&] { regional = regional_search(q, t, core.paths, threads); });
    timings.run("post_gate1", [&] {
        gate1 =
            novel_gate(q, t, *baseline, regional.raw, false, independent ? &g1 : nullptr, audit);
        frozen.emplace(*baseline);
        first = frozen->append(gate1);
    });
    timings.run("post_coarse", [&] { coarse = coarse_search(q, t, first, threads); });
    timings.run("post_gate2", [&] {
        gate2 = novel_gate(q, t, first, coarse.raw, false, independent ? &g2 : nullptr, audit);
        second = frozen->append(gate2);
    });
    timings.run("post_gaps", [&] { gaps = gap_search(q, t, second, threads); });
    timings.run("post_gate3", [&] {
        gate3 = novel_gate(q, t, second, gaps.raw, false, independent ? &g3 : nullptr, audit);
        prior = frozen->append(gate3);
    });
    auto pool = regional.raw;
    pool.insert(pool.end(), coarse.raw.begin(), coarse.raw.end());
    pool.insert(pool.end(), gaps.raw.begin(), gaps.raw.end());
    pool.insert(pool.end(), core.paths.begin(), core.paths.end());
    out.raw = deduplicate(pool);
    RelationPaths continuous, accepted, selected;
    LocalImprovement local;
    timings.run("post_continuous", [&] {
        continuous = novel_gate(q, t, prior, out.raw, true, independent ? &g4 : nullptr, audit);
    });
    timings.run("post_context", [&] {
        accepted = context_filter(q, t, prior, continuous);
        selected = frozen->append(accepted);
        frozen.reset();
    });
    timings.run("post_local", [&] {
        local = local_improve(q, t, selected);
        out.local = local.paths;
    });
    if (audit)
        out.audit = Value::object({{"regional", search_value(regional)},
                                   {"first", paths_value(first)},
                                   {"coarse", search_value(coarse)},
                                   {"second", paths_value(second)},
                                   {"gaps", search_value(gaps)},
                                   {"prior", paths_value(prior)},
                                   {"raw", paths_value(out.raw)},
                                   {"continuous", paths_value(continuous)},
                                   {"accepted", paths_value(accepted)},
                                   {"selected", paths_value(selected)},
                                   {"local", std::move(local.audit)}});
    else
        out.audit =
            Value::object({{"regional", Value::object({{"counts", count_values(regional.counts)}})},
                           {"coarse", Value::object({{"counts", count_values(coarse.counts)}})},
                           {"gaps", Value::object({{"counts", count_values(gaps.counts)}})}});
    if (independent) {
        auto guard = Value::object({{"schema_version", "independent-novel-evidence-v1"}});
        guard["regional"] = std::move(g1);
        guard["coarse"] = std::move(g2);
        guard["gaps"] = std::move(g3);
        guard["continuous"] = std::move(g4);
        out.audit["quality_guard"] = std::move(guard);
    }
    if (recover) {
        out.audit["candidate_recovery"] = std::move(recovery.audit);
        if (audit)
            out.audit["recovered"] = paths_value(recovery.paths);
    }
    return out;
}
}  // namespace standalone
