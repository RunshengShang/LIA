#pragma once
namespace lia_anchored {
struct Score {
    i64 coding = 0, evidence = 0;
};
inline bool less(Score a, Score b) {
    return std::tie(a.coding, a.evidence) < std::tie(b.coding, b.evidence);
}
inline bool equal(Score a, Score b) {
    return a.coding == b.coding && a.evidence == b.evidence;
}
inline Score plus(Score a, Score b) {
    require(b.coding >= 0 && b.evidence >= 0 && a.coding <= INT64_MAX - b.coding &&
                a.evidence <= INT64_MAX - b.evidence,
            "coding rank overflow");
    return {a.coding + b.coding, a.evidence + b.evidence};
}
inline void run(RankLayout& layout, const std::vector<i64>& weights,
                const std::vector<unsigned char>& coding, int direction, bool reverse,
                std::vector<Score>& scores, std::vector<i64>& parents) {
    const auto n = weights.size();
    require(n == layout.order.size() && coding.size() == n && (direction == 1 || direction == -1),
            "coding DP sizes");
    scores.assign(n, {});
    parents.assign(n, -1);
    std::fill(layout.tree.begin(), layout.tree.end(), RankLayout::Item{-1, -1});
    const bool flipped = direction * (reverse ? -1 : 1) < 0;
    auto rank = [&](i64 i) {
        return flipped ? layout.distinct - 1 - layout.target_rank[i] : layout.target_rank[i];
    };
    auto better = [&](i64 a, i64 b) {
        return a >= 0 &&
               (b < 0 || less(scores[b], scores[a]) || (equal(scores[a], scores[b]) && a < b));
    };
    auto group = [&](std::size_t begin, std::size_t end) {
        for (auto z = begin; z < end; ++z) {
            auto i = layout.order[z];
            i64 best = -1;
            for (auto k = rank(i); k; k -= k & -k)
                if (better(layout.tree[k].second, best))
                    best = layout.tree[k].second;
            require(weights[i] > 0 && coding[i] <= 1, "coding pair weight");
            scores[i] = plus(best < 0 ? Score{} : scores[best], {coding[i], weights[i]});
            parents[i] = best;
        }
        for (auto z = begin; z < end; ++z) {
            auto i = layout.order[z];
            for (auto k = rank(i) + 1; k < layout.tree.size(); k += k & -k)
                if (better(i, layout.tree[k].second))
                    layout.tree[k].second = i;
        }
    };
    if (!reverse) {
        for (std::size_t begin = 0; begin < n;) {
            auto end = begin + 1;
            while (end < n && layout.q[layout.order[end]] == layout.q[layout.order[begin]])
                ++end;
            group(begin, end);
            begin = end;
        }
    } else
        for (auto end = n; end;) {
            auto begin = end - 1;
            while (begin && layout.q[layout.order[begin - 1]] == layout.q[layout.order[end - 1]])
                --begin;
            group(begin, end);
            end = begin;
        }
}
struct RunSupport {
    i64 feasible = 0, selected = 0, optimal = 0;
};
struct Result {
    RankResult result;
    Score score;
    std::vector<RunSupport> support;
    i64 feasible = 0, required = 0, exceptions = 0;
    bool skipped = false;
};
inline Result rank_global(const std::vector<RankRun>& runs, const std::vector<i64>& weights,
                          const std::vector<unsigned char>& coding, int direction,
                          const std::vector<std::pair<i64, i64>>& required, bool capture_support,
                          bool only_if_optional = false) {
    require(direction == 1 || direction == -1, "coding rank direction");
    std::vector<i64> rq, rt;
    for (auto [x, y] : required) {
        require(x >= 0 && y >= 0, "negative anchor");
        if (!rq.empty())
            require(rq.back() < x && rt.back() < direction * y, "anchor order");
        rq.push_back(x);
        rt.push_back(direction * y);
    }
    std::vector<i64> q, t, w, strand, source;
    std::vector<unsigned char> mask;
    std::size_t at = 0;
    Result out;
    out.support.resize(runs.size());
    out.required = required.size();
    bool optional_coding = false;
    for (std::size_t ri = 0; ri < runs.size(); ++ri) {
        auto p = runs[ri];
        require(p.qs >= 0 && p.qe >= p.qs && p.ts >= 0 && p.te >= p.ts &&
                    p.qe - p.qs == p.te - p.ts && (p.strand == 1 || p.strand == -1),
                "invalid coding run");
        for (i64 x = p.qs; x < p.qe; ++x) {
            require(at < weights.size() && at < coding.size(), "coding rank pair count");
            i64 y = p.strand == 1 ? p.ts + (x - p.qs) : p.te - 1 - (x - p.qs);
            auto a = std::lower_bound(rq.begin(), rq.end(), x) - rq.begin(),
                 b = std::lower_bound(rt.begin(), rt.end(), direction * y) - rt.begin();
            bool xforced = a < i64(rq.size()) && rq[a] == x,
                 yforced = b < i64(rt.size()) && rt[b] == direction * y;
            if (a == b && xforced == yforced && (!xforced || p.strand == direction)) {
                q.push_back(x);
                t.push_back(y);
                w.push_back(weights[at]);
                mask.push_back(coding[at]);
                strand.push_back(p.strand);
                source.push_back(ri);
                ++out.support[ri].feasible;
                optional_coding |= !xforced && coding[at];
            }
            ++at;
        }
    }
    require(at == weights.size() && at == coding.size(), "coding rank pair count");
    out.feasible = q.size();
    if (q.empty()) {
        require(required.empty(), "missing required anchors");
        return out;
    }
    if (only_if_optional && !optional_coding) {
        out.skipped = true;
        return out;
    }
    RankLayout layout(q.data(), t.data(), q.size());
    std::vector<Score> forward, backward;
    std::vector<i64> parents;
    run(layout, w, mask, direction, false, forward, parents);
    i64 last = 0;
    for (i64 i = 1; i < i64(q.size()); ++i)
        if (less(forward[last], forward[i]))
            last = i;
    out.score = forward[last];
    std::vector<i64> chosen;
    for (i64 i = last; i >= 0; i = parents[i])
        chosen.push_back(i);
    std::reverse(chosen.begin(), chosen.end());
    std::size_t mandatory = 0;
    for (auto i : chosen) {
        i64 x = q[i], y = t[i], s = strand[i];
        ++out.support[source[i]].selected;
        out.exceptions += s != direction;
        if (mandatory < required.size() && required[mandatory].first == x) {
            require(required[mandatory].second == y && s == direction, "required anchor changed");
            ++mandatory;
        }
        if (!out.result.paths.empty()) {
            auto& p = out.result.paths.back();
            if (p.qe == x && p.strand == s && (s == 1 ? p.te == y : p.ts == y + 1)) {
                p.qe = x + 1;
                p.ts = std::min(p.ts, y);
                p.te = std::max(p.te, y + 1);
                continue;
            }
        }
        out.result.paths.push_back({x, x + 1, y, y + 1, s});
    }
    require(mandatory == required.size(), "required anchor lost");
    if (capture_support) {
        run(layout, w, mask, direction, true, backward, parents);
        for (std::size_t i = 0; i < q.size(); ++i) {
            Score suffix{backward[i].coding - mask[i], backward[i].evidence - w[i]};
            auto through = plus(forward[i], suffix);
            if (equal(through, out.score))
                ++out.support[source[i]].optimal;
        }
    }
    return out;
}
inline std::vector<std::pair<i64, i64>> exact_anchors(const std::vector<RankRun>& paths,
                                                      const std::string& q, const std::string& t,
                                                      int direction) {
    std::vector<std::pair<i64, i64>> out;
    for (auto p : paths) {
        if (p.strand != direction)
            continue;
        require(p.qs >= 0 && p.ts >= 0 && std::uint64_t(p.qe) <= q.size() &&
                    std::uint64_t(p.te) <= t.size(),
                "exact anchor outside sequence");
        i64 start = p.qs;
        auto emit = [&](i64 end) {
            if (end - start >= 12)
                for (i64 x = start; x < end; ++x)
                    out.push_back({x, p.strand == 1 ? p.ts + (x - p.qs) : p.te - 1 - (x - p.qs)});
        };
        for (i64 x = p.qs; x < p.qe; ++x) {
            i64 y = p.strand == 1 ? p.ts + (x - p.qs) : p.te - 1 - (x - p.qs);
            char a = q[std::size_t(x)], b = t[std::size_t(y)];
            if (p.strand != 1)
                b = lia_synonymous::complement(b);
            if (lia_synonymous::base(a) < 0 || a != b) {
                emit(x);
                start = x + 1;
            }
        }
        emit(p.qe);
    }
    std::sort(out.begin(), out.end());
    return out;
}
}  // namespace lia_anchored

#include <engine/anchored_partition.hpp>
