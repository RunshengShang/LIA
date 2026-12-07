#pragma once
// Local short seeds supplement long exact words only inside established
// two-sided homologous corridors.
namespace standalone {
inline SearchResult micro_seed_search(const std::string& q, const std::string& t,
                                      const RelationPaths& old, unsigned threads) {
    SearchResult result;
    auto& counts = result.counts;
    std::vector<int> usedq(q.size() + 1), usedt(t.size() + 1);
    for (const auto& p : old)
        dna::runs(p, [&](i64 x, i64 v, i64 n, char op) {
            if (op == 'I' || op == 'D')
                return;
            for (i64 i = 0; i < n; ++i) {
                usedq[x + i + 1] = 1;
                usedt[(p.reverse ? -v - 1 - i : v + i) + 1] = 1;
            }
        });
    for (std::size_t i = 1; i < usedq.size(); ++i)
        usedq[i] += usedq[i - 1];
    for (std::size_t i = 1; i < usedt.size(); ++i)
        usedt[i] += usedt[i - 1];
    const auto reverse = dna::reverse_complement(t);
    struct Proposal {
        Region region;
        int score;
    };
    std::vector<Proposal> proposals;
    std::set<decltype(region_key(Region{}))> seen;
    constexpr int k = 7, word_count = 1 << (2 * k);
    std::array<int, word_count> head, frequency_q, frequency_t;
    for (bool rev : {false, true}) {
        auto anchors = rescue::anchors(q, t, old);
        anchors.erase(std::remove_if(anchors.begin(), anchors.end(),
                                     [&](const auto& x) { return x.reverse != rev; }),
                      anchors.end());
        const auto& target = rev ? reverse : t;
        for (std::size_t i = 1; i < anchors.size(); ++i) {
            const auto& left = anchors[i - 1];
            const auto& right = anchors[i];
            const int a = left.b, b = right.a, c = left.d, d = right.c;
            const int nq = b - a, nt = d - c;
            if (nq < 16 || nt < 16 || std::max(nq, nt) > 8192 ||
                std::max(nq, nt) > 4 * std::min(nq, nt))
                continue;
            const int tq0 = rev ? int(t.size()) - d : c, tq1 = rev ? int(t.size()) - c : d;
            if (nq - (usedq[b] - usedq[a]) < 16 || nt - (usedt[tq1] - usedt[tq0]) < 16)
                continue;
            ++counts["bounded_corridors"];
            auto qkeys = competitive::forward_keys(q.substr(a, nq), k),
                 tkeys = competitive::forward_keys(target.substr(c, nt), k);
            head.fill(-1);
            frequency_q.fill(0);
            frequency_t.fill(0);
            std::vector<int> next(nt, -1);
            for (int x = 0; x + k <= nq; ++x)
                if (qkeys[x] != UINT32_MAX)
                    ++frequency_q[qkeys[x]];
            for (int y = nt - k; y >= 0; --y)
                if (tkeys[y] != UINT32_MAX) {
                    const auto key = tkeys[y];
                    ++frequency_t[key];
                    next[y] = head[key];
                    head[key] = y;
                }
            // A distinct second non-overlapping word must agree in diagonal.
            // The window is nominated before DP; short words alone never emit
            // homology and the caller retains full Markov/rival qualification.
            std::unordered_map<int, int> prior;
            for (int x = 0; x + k <= nq; ++x) {
                const auto key = qkeys[x];
                if (key == UINT32_MAX || frequency_q[key] > 8 || frequency_t[key] > 8 ||
                    frequency_t[key] == 0)
                    continue;
                if (usedq[a + x + k] != usedq[a + x])
                    continue;
                for (int y = head[key]; y >= 0; y = next[y]) {
                    const int lo = rev ? int(t.size()) - c - y - k : c + y, hi = lo + k;
                    if (usedt[hi] != usedt[lo])
                        continue;
                    ++counts["rare_seed_pairs"];
                    const int diag = y - x;
                    auto found = prior.find(diag);
                    if (found == prior.end()) {
                        prior[diag] = x;
                        continue;
                    }
                    const int first = found->second;
                    if (x - first < k)
                        continue;
                    if (x - first > 128) {
                        found->second = x;
                        continue;
                    }
                    int score = 0;
                    for (int z = first; z < x + k; ++z)
                        score += competitive::substitution(q[a + z], target[c + z + diag]);
                    if (score < 2000)
                        continue;
                    const int qs = std::max(a, a + first - 64), qe = std::min(b, a + x + k + 64);
                    const int ts = std::max(c, c + first + diag - 64),
                              te = std::min(d, c + x + diag + k + 64);
                    Region region{qs, qe, ts, te, rev};
                    if (seen.insert(region_key(region)).second)
                        proposals.push_back({region, score});
                    // Subsequent distant evidence may nominate another window.
                    found->second = x;
                }
            }
        }
    }
    std::stable_sort(proposals.begin(), proposals.end(), [](const auto& a, const auto& b) {
        return std::make_tuple(-a.score, area(a.region), region_key(a.region)) <
               std::make_tuple(-b.score, area(b.region), region_key(b.region));
    });
    counts["proposed_windows"] = proposals.size();
    std::vector<Region> admitted;
    std::set<std::tuple<i64, i64, i64, bool>> bins;
    i64 cells = 0;
    for (const auto& p : proposals) {
        const auto& r = p.region;
        auto bin = std::make_tuple(r.qs / 64, r.qe / 64, (r.ts - r.qs) / 32, r.reverse);
        if (!bins.insert(bin).second)
            continue;
        if (admitted.size() >= 128 || cells + area(r) > 16000000)
            continue;
        admitted.push_back(r);
        cells += area(r);
    }
    counts["searched_windows"] = admitted.size();
    counts["dp_cells"] = cells;
    OrderedFirst<LocalHit> batch(admitted.size(), threads);
    i64 charged = 0;
    for (std::size_t i = 0; i < admitted.size(); ++i) {
        batch.prepare(
            i, 16000000 - charged, [&](auto j) { return area(admitted[j]); },
            [&](auto j) { return area(admitted[j]); },
            [&](auto j) {
                auto r = admitted[j];
                return first_rectangle(
                    std::string_view(q).substr(r.qs, r.qe - r.qs),
                    std::string_view(r.reverse ? reverse : t).substr(r.ts, r.te - r.ts));
            });
        const auto r = admitted[i];
        auto ready = batch.take(i);
        auto hit = ready ? std::move(*ready)
                         : first_rectangle(
                               std::string_view(q).substr(r.qs, r.qe - r.qs),
                               std::string_view(r.reverse ? reverse : t).substr(r.ts, r.te - r.ts));
        charged += area(r);
        if (hit.score <= 0 || hit.qs == hit.qe)
            continue;
        result.raw.push_back({r.qs + hit.qs, r.qs + hit.qe,
                              r.reverse ? i64(t.size()) - r.ts - hit.te : r.ts + hit.ts,
                              r.reverse ? i64(t.size()) - r.ts - hit.ts : r.ts + hit.te, r.reverse,
                              cigar(hit.ops), "micro-gap-" + std::to_string(result.raw.size())});
    }
    return result;
}

// Serialize the same paired coordinates using a gapped CIGAR instead of one
// JSON object per pair run. Only a one-axis gap of <=32 bases is coalesced;
// structural jumps, two-axis gaps and changes of orientation remain separate.
inline RelationPaths compact_output(const RelationPaths& input) {
    auto paths = input;
    std::stable_sort(paths.begin(), paths.end(), [](const auto& a, const auto& b) {
        return std::tie(a.qs, a.qe, a.ts, a.te, a.reverse) <
               std::tie(b.qs, b.qe, b.ts, b.te, b.reverse);
    });
    RelationPaths out;
    out.reserve(paths.size());
    for (const auto& p : paths) {
        bool merged = false;
        if (!out.empty()) {
            auto& prior = out.back();
            const i64 dq = p.qs - prior.qe, dt = p.reverse ? prior.ts - p.te : p.ts - prior.te;
            if (prior.reverse == p.reverse && dq >= 0 && dt >= 0 && std::max(dq, dt) <= 32 &&
                (dq == 0 || dt == 0)) {
                std::string gap;
                if (dq)
                    gap += std::to_string(dq) + 'I';
                if (dt)
                    gap += std::to_string(dt) + 'D';
                prior.cigar = join({prior.cigar, gap, p.cigar});
                prior.qe = p.qe;
                prior.ts = std::min(prior.ts, p.ts);
                prior.te = std::max(prior.te, p.te);
                merged = true;
            }
        }
        if (!merged)
            out.push_back(p);
    }
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i].id = "primary-" + std::to_string(i);
    return out;
}
}  // namespace standalone
