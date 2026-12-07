#pragma once
namespace lia_anchored {
// Every required anchor separates independent strictly ordered regions.
// Stable bucket placement retains the original index used to break DP ties.
inline Result rank_partitioned(const std::vector<RankRun>& runs, const std::vector<i64>& weights,
                               const std::vector<unsigned char>& coding, int direction,
                               const std::vector<std::pair<i64, i64>>& required,
                               bool capture_support, bool only_if_optional = false) {
    require(direction == 1 || direction == -1, "coding rank direction");
    require(required.size() < (std::numeric_limits<std::size_t>::max() - 2) / 2,
            "anchor partition size");
    std::vector<i64> rq, rt;
    for (auto [x, y] : required) {
        require(x >= 0 && y >= 0, "negative anchor");
        if (!rq.empty())
            require(rq.back() < x && rt.back() < direction * y, "anchor order");
        rq.push_back(x);
        rt.push_back(direction * y);
    }
    struct Node {
        i64 q, t, weight, source;
        std::size_t group;
        int strand;
        unsigned char coding;
    };
    std::vector<Node> nodes;
    std::vector<std::size_t> offsets(2 * required.size() + 2);
    Result out;
    out.required = required.size();
    out.support.resize(runs.size());
    std::size_t at = 0;
    bool optional_coding = false;
    for (std::size_t ri = 0; ri < runs.size(); ++ri) {
        auto p = runs[ri];
        require(p.qs >= 0 && p.qe >= p.qs && p.ts >= 0 && p.te >= p.ts &&
                    p.qe - p.qs == p.te - p.ts && (p.strand == 1 || p.strand == -1),
                "invalid coding run");
        auto a = std::size_t(std::lower_bound(rq.begin(), rq.end(), p.qs) - rq.begin());
        i64 first = p.strand == 1 ? p.ts : p.te - 1;
        auto b =
            std::size_t(std::lower_bound(rt.begin(), rt.end(), direction * first) - rt.begin());
        for (i64 x = p.qs; x < p.qe; ++x) {
            require(at < weights.size() && at < coding.size(), "coding rank pair count");
            i64 y = p.strand == 1 ? p.ts + (x - p.qs) : p.te - 1 - (x - p.qs),
                oriented = direction * y;
            while (a < rq.size() && rq[a] < x)
                ++a;
            if (p.strand == direction) {
                while (b < rt.size() && rt[b] < oriented)
                    ++b;
            } else {
                while (b && rt[b - 1] >= oriented)
                    --b;
            }
            bool xforced = a < rq.size() && rq[a] == x,
                 yforced = b < rt.size() && rt[b] == oriented;
            if (a == b && xforced == yforced && (!xforced || p.strand == direction)) {
                auto group = 2 * a + std::size_t(xforced);
                nodes.push_back({x, y, weights[at], i64(ri), group, int(p.strand), coding[at]});
                ++offsets[group];
                ++out.support[ri].feasible;
                optional_coding |= !xforced && coding[at];
            }
            ++at;
        }
    }
    require(at == weights.size() && at == coding.size(), "coding rank pair count");
    out.feasible = nodes.size();
    if (nodes.empty()) {
        require(required.empty(), "missing required anchors");
        return out;
    }
    if (only_if_optional && !optional_coding) {
        out.skipped = true;
        return out;
    }
    for (std::size_t i = 1; i < offsets.size(); ++i)
        offsets[i] += offsets[i - 1];
    std::vector<std::size_t> order(nodes.size());
    for (auto i = nodes.size(); i;) {
        --i;
        order[--offsets[nodes[i].group]] = i;
    }
    auto value = [&](const Node& n) {
        require(n.weight > 0 && n.coding <= 1, "coding pair weight");
        return Score{n.coding, n.weight};
    };
    auto emit = [&](const Node& n) {
        ++out.support[n.source].selected;
        out.exceptions += n.strand != direction;
        if (!out.result.paths.empty()) {
            auto& p = out.result.paths.back();
            if (p.qe == n.q && p.strand == n.strand &&
                (n.strand == 1 ? p.te == n.t : p.ts == n.t + 1)) {
                p.qe = n.q + 1;
                p.ts = std::min(p.ts, n.t);
                p.te = std::max(p.te, n.t + 1);
                return;
            }
        }
        out.result.paths.push_back({n.q, n.q + 1, n.t, n.t + 1, n.strand});
    };
    std::vector<i64> q, t, w, parents, chosen;
    std::vector<unsigned char> mask;
    std::vector<Score> forward, backward;
    for (std::size_t group = 0; group + 1 < offsets.size(); ++group) {
        auto begin = offsets[group], end = offsets[group + 1];
        if (begin == end) {
            require(!(group % 2), "missing required anchors");
            continue;
        }
        if (group % 2 || end == begin + 1) {
            auto best = begin;
            auto score = value(nodes[order[begin]]);
            for (auto z = begin + 1; z < end; ++z) {
                auto candidate = value(nodes[order[z]]);
                if (less(score, candidate)) {
                    best = z;
                    score = candidate;
                }
            }
            emit(nodes[order[best]]);
            out.score = plus(out.score, score);
            if (capture_support)
                for (auto z = begin; z < end; ++z)
                    if (equal(value(nodes[order[z]]), score))
                        ++out.support[nodes[order[z]].source].optimal;
            continue;
        }
        q.clear();
        t.clear();
        w.clear();
        mask.clear();
        for (auto z = begin; z < end; ++z) {
            const auto& n = nodes[order[z]];
            q.push_back(n.q);
            t.push_back(n.t);
            w.push_back(n.weight);
            mask.push_back(n.coding);
        }
        RankLayout layout(q.data(), t.data(), q.size());
        run(layout, w, mask, direction, false, forward, parents);
        i64 last = 0;
        for (i64 i = 1; i < i64(q.size()); ++i)
            if (less(forward[last], forward[i]))
                last = i;
        const auto score = forward[last];
        out.score = plus(out.score, score);
        chosen.clear();
        for (i64 i = last; i >= 0; i = parents[i])
            chosen.push_back(i);
        for (auto it = chosen.rbegin(); it != chosen.rend(); ++it)
            emit(nodes[order[begin + *it]]);
        if (capture_support) {
            if (chosen.size() == q.size()) {
                for (auto z = begin; z < end; ++z)
                    ++out.support[nodes[order[z]].source].optimal;
            } else {
                run(layout, w, mask, direction, true, backward, parents);
                for (std::size_t i = 0; i < q.size(); ++i) {
                    auto through = plus(
                        forward[i], {backward[i].coding - mask[i], backward[i].evidence - w[i]});
                    if (equal(through, score))
                        ++out.support[nodes[order[begin + i]].source].optimal;
                }
            }
        }
    }
    return out;
}
inline Result rank(const std::vector<RankRun>& runs, const std::vector<i64>& weights,
                   const std::vector<unsigned char>& coding, int direction,
                   const std::vector<std::pair<i64, i64>>& required, bool capture_support,
                   bool only_if_optional = false) {
    if (std::getenv("LIA_NO_PARTITIONED_CODING"))
        return rank_global(runs, weights, coding, direction, required, capture_support,
                           only_if_optional);
    return rank_partitioned(runs, weights, coding, direction, required, capture_support,
                            only_if_optional);
}
}  // namespace lia_anchored
